"""Write a non-circular, sorted SHA-256 manifest for the repository release."""
from pathlib import Path
import hashlib,json
ROOT=Path(__file__).resolve().parent

def main():
    files=[]
    for p in sorted(ROOT.rglob('*')):
        if not p.is_file():continue
        rel=p.relative_to(ROOT)
        if p.name=='release_manifest.json' or any(x in rel.parts for x in ['.git','__pycache__','.venv']):continue
        if rel.as_posix().startswith(('checks/logs/', 'aggregation/build/')) or p.suffix in ['.zip','.pyc','.pyo']:continue
        files.append(dict(path=rel.as_posix(),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    result=dict(release='aggregation-2027-01-01',repository='https://github.com/Raymond-Zhou-2005/pcv-structured-model',
                release_date='2027-01-01',publication_status='versioned public research release',
                base_release='v1.0.1',base_commit='e9694477f7604eccc8933e79c5118098af9ce8d3',
                manifest_scope='All retained release files except this manifest, local aggregation builds, transient logs, caches and nested ZIPs',
                evidence_scope='Arithmetic and computational reproducibility; empirical parameter qualifications remain in the ledgers',
                files=files)
    (ROOT/'release_manifest.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('Manifest:',len(files),'files')

if __name__=='__main__':main()
