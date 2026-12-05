# Contributors: Zi Jia Goh and Siyou He
"""Render consensus DBN folds as an A4 vector overview."""
from pathlib import Path
import argparse, csv, hashlib, json, re, subprocess
from concurrent.futures import ThreadPoolExecutor
import xml.etree.ElementTree as ET
import fitz
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

REPO=Path(__file__).resolve().parent.parent

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--dbn',type=Path,default=REPO/'work/consensus/consensus.dbn')
    ap.add_argument('--summary',type=Path,default=REPO/'work/clustering/clade_summary.csv')
    ap.add_argument('--jar',type=Path,default=REPO/'tools/VARNA.jar')
    ap.add_argument('--output',type=Path,default=REPO/'work/figures')
    args=ap.parse_args()
    OUT=args.output.resolve(); OUT.mkdir(parents=True,exist_ok=True)
    CACHE=OUT/'individual_svg'; CACHE.mkdir(exist_ok=True)
    DBN=args.dbn.resolve(); JAR=args.jar.resolve()
    if not JAR.is_file(): raise FileNotFoundError('Download VARNA.jar as described in tools/README.md')
    lines=[s.strip() for s in DBN.read_text().splitlines() if s.strip()]
    records=[]
    for i in range(0,len(lines),3):
        label=lines[i].removeprefix('>Clade '); seq,dot=lines[i+1:i+3]
        assert len(seq)==len(dot) and set(dot)<=set('.()')
        stack=[]
        for j,c in enumerate(dot):
            if c=='(':stack.append(j)
            elif c==')':assert stack;stack.pop()
        assert not stack
        records.append((label,seq,dot))
    assert len(records)==100 and len({r[0] for r in records})==100
    current={r['clade']:set(r['members'].split(';')) for r in csv.DictReader(args.summary.open()) if r['locarna_eligible']=='True'}
    assert set(current)=={r[0] for r in records}
    def render(record):
        label,seq,dot=record
        command=['java','-Djava.awt.headless=true','-cp',str(JAR),'fr.orsay.lri.varna.applications.VARNAcmd',
                 '-sequenceDBN',seq,'-structureDBN',dot,'-algorithm','naview',
                 '-fillBases','false','-drawBases','true','-baseOutline','#000000',
                 '-baseName','#000000','-backbone','#000000','-bp','#000000',
                 '-bpStyle','simple','-periodNum','0','-o',str(CACHE/f'{label}.svg')]
        result=subprocess.run(command,capture_output=True,text=True)
        assert result.returncode==0,(label,result.stderr)
        root=ET.parse(CACHE/f'{label}.svg').getroot()
        elements=list(root)
        assert all(e.tag.split('}')[-1] in ['line','circle','text'] for e in elements)
        texts=[e.text for e in elements if e.tag.endswith('text')]
        circles=[e for e in elements if e.tag.endswith('circle')]
        assert ''.join(texts)==seq and len(circles)==len(seq)
        assert all(e.get('fill')=='none' for e in circles)
        xs=[];ys=[]
        for e in circles:
            x,y,r=map(float,[e.get('cx'),e.get('cy'),e.get('r')])
            xs.extend([x-r-2,x+r+2]);ys.extend([y-r-2,y+r+2])
        return elements,(min(xs),min(ys),max(xs),max(ys))
    with ThreadPoolExecutor(max_workers=4) as pool:
        drawings=list(pool.map(render,records))
    # Built-in Helvetica avoids platform-specific font paths.
    path=OUT/'supplementary_rna_structure_overview_A4.pdf'
    c=canvas.Canvas(str(path),pagesize=A4,pageCompression=1)
    c.setTitle('Consensus RNA structures of 100 retained IS clades')
    c.setAuthor('')
    w,h=A4; margin=18; gap=5; top=36; bottom=20
    cw=(w-2*margin-9*gap)/10; ch=(h-top-bottom)/10
    c.setFont('Helvetica-Bold',11)
    c.drawString(margin,h-20,'Consensus RNA structures by clade')
    metadata=[]
    for k,((label,seq,dot),(elements,bounds)) in enumerate(zip(records,drawings)):
        row,col=divmod(k,10); x=margin+col*(cw+gap); y=h-top-row*ch
        c.setFillColorRGB(0,0,0); c.setFont('Helvetica-Bold',6)
        title=f'{label} (n={len(current[label])})'
        assert c.stringWidth(title,'Helvetica-Bold',6)<=cw
        c.drawString(x,y,title)
        x0,y0,x1,y1=bounds
        aw=cw-1;ah=ch-14;scale=min(aw/(x1-x0),ah/(y1-y0))
        ox=x+(cw-scale*(x1-x0))/2; oy=y-7-(ah-scale*(y1-y0))/2
        def xy(a,b):return ox+(a-x0)*scale,oy-(b-y0)*scale
        for e in elements:
            tag=e.tag.split('}')[-1]
            c.setStrokeColorRGB(0,0,0);c.setFillColorRGB(0,0,0)
            c.setLineWidth(float(e.get('stroke-width','1'))*scale)
            if tag=='line':
                c.line(*xy(float(e.get('x1')),float(e.get('y1'))),*xy(float(e.get('x2')),float(e.get('y2'))))
            elif tag=='circle':
                c.circle(*xy(float(e.get('cx')),float(e.get('cy'))),float(e.get('r'))*scale,stroke=1,fill=0)
            else:
                c.setFont('Helvetica',float(e.get('font-size'))*scale)
                c.drawCentredString(*xy(float(e.get('x')),float(e.get('y'))),e.text)
        metadata.append(dict(clade=label,n=len(current[label]),consensus_nt=len(seq),circles=len(seq),base_font_pt=7.5*scale,label_matches_summary=True))
    c.setFont('Helvetica',5.5)
    c.drawString(margin,11,'n = IS elements per clade. Consensus folds; structures scaled individually to fit.')
    c.showPage();c.save()
    with fitz.open(path) as d:
        assert len(d)==1 and abs(d[0].rect.width-A4[0])<.01
        svg=ET.fromstring(d[0].get_svg_image(text_as_path=True))
        svg.set('width','210mm'); svg.set('height','297mm')
        ET.register_namespace('', 'http://www.w3.org/2000/svg')
        ET.register_namespace('xlink', 'http://www.w3.org/1999/xlink')
        ET.ElementTree(svg).write(path.with_suffix('.svg'),encoding='utf-8',xml_declaration=True)
        text=d[0].get_text()
        assert all(f'{label} (n={len(current[label])})' in text for label,_,_ in records)
        d[0].get_pixmap(matrix=fitz.Matrix(2,2)).save(OUT/'supplementary_rna_structure_overview_A4_preview.png')
        d[0].get_pixmap(matrix=fitz.Matrix(12,12),clip=fitz.Rect(16,27,130,113)).save(CACHE/'detail_AB.png')
    report=dict(clades=100,page_size='A4 portrait',pages=1,dbn_labels_match_summary=True,
                input_dbn_sha256=hashlib.sha256(DBN.read_bytes()).hexdigest(),
                renderer='VARNA 3.93 NAView',jar_sha256=hashlib.sha256(JAR.read_bytes()).hexdigest(),
                base_fill='none',base_letters='black',outlines='black',base_pair_style='simple',clade_details=metadata)
    (OUT/'figure_validation.json').write_text(json.dumps(report,indent=2))
    print('Created',path, 'with',sum(len(r[1]) for r in records),'unfilled base circles',flush=True)

if __name__=='__main__':main()
