# Contributors: Zi Jia Goh and Siyou He
import csv, json, subprocess, sys, tempfile, unittest
from pathlib import Path
import openpyxl
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from consensus_core import parse_pp, consensus_and_structure
from prepare_flanks import extract

class PipelineTests(unittest.TestCase):
    def test_flank_boundary(self):
        self.assertEqual(extract('C'*50+'A'*205, 'G'*50+'C'*100), 'A'*205+'G'*50)
        self.assertEqual(extract('T'*220,'T'*60),'U'*255)
        with self.assertRaises(ValueError): extract('A'*204,'G'*50)

    def test_consensus_gap_tie_and_crossing(self):
        seq,dot,n=consensus_and_structure(['A-CGU','G-CGU'],[(1,4,.9),(3,5,.8),(1,5,.7)])
        self.assertEqual(seq,'ACGU')  # A/G tie uses alphabetical order; all-gap column removed.
        self.assertEqual(dot,'(.).') # Crossing pair and reused nucleotide rejected.
        self.assertEqual(n,1)

    def test_nested_pairs(self):
        self.assertEqual(consensus_and_structure(['AACGUU'],[(1,6,.8),(2,5,.7)])[1],'((..))')

    def test_pp_roundtrip(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'result.pp'
            path.write_text('#PP 2.0\n#SECTION SEQUENCES\n1 ACGU\n2 ACGU\n#END\n#SECTION BASEPAIRS\n1 4 0.9\n2 3 0.7\n#END\n')
            seqs,pairs=parse_pp(path)
            self.assertEqual(len(seqs),2)
            self.assertEqual(consensus_and_structure(seqs,pairs),('ACGU','(())',2))

    def test_clustering_accepts_separate_matrix_and_workbook_paths(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); matrix=root/'from_upstream.csv'; workbook=root/'metadata.xlsx'; output=root/'output'
            ids=['1','2','3','4']
            values=[[1,.9,.5,.2],[.9,1,.6,.3],[.5,.6,1,.4],[.2,.3,.4,1]]
            with matrix.open('w',newline='') as f:
                writer=csv.writer(f); writer.writerow(['',*ids])
                for name,row in zip(ids,values): writer.writerow([name,*row])
            wb=openpyxl.Workbook(); ws=wb.active; ws.title='SUMMARY'
            ws.append(['id','unused','cds','unused','unused','unused','left','right'])
            for name in ids[:3]: ws.append([name,'','A'*60,'','','','C'*220,'G'*135])
            ws.append(['4','','A'*60,'','','','C'*220,'G'*134]); wb.save(workbook); wb.close()
            subprocess.run([sys.executable,str(Path(__file__).resolve().parents[1]/'scripts/cluster.py'),
                            '--matrix',str(matrix),'--workbook',str(workbook),
                            '--output',str(output)],check=True,capture_output=True,text=True)
            report=json.loads((output/'validation.json').read_text())
            self.assertEqual(report['clustered'],3)
            self.assertEqual(report['source_paths']['fulltm_norm.csv'],str(matrix.resolve()))
            self.assertEqual(json.loads((output/'input_ids.json').read_text()),ids[:3])
            with (output/'clade_summary.csv').open(newline='') as f:
                summary=list(csv.DictReader(f))
            self.assertEqual(summary[0]['clade'],'clade_001')
            self.assertEqual(summary[0]['members'],'1;2;3')

if __name__=='__main__':unittest.main()
