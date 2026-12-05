# External programs

Install Java (a Java runtime on PATH) and obtain VARNA 3.93 from the authors:
https://varna.lisn.upsaclay.fr/bin/VARNAv3-93.jar

Save it as `tools/VARNA.jar`, or supply `--jar /path/to/VARNA.jar`.
The JAR is not redistributed in this repository; consult its own license.

Install LocARNA on Linux, WSL, or an HPC system, for example in a separate environment:

```bash
conda create -n locarna -c conda-forge -c bioconda locarna
conda activate locarna
mlocarna --version
```

LocARNA source and documentation: https://github.com/s-will/LocARNA
`run_locarna.py` records the installed LocARNA version with every run. Java and LocARNA are not Python dependencies.
