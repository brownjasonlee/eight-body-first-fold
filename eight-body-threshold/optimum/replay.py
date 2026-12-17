"""Verify packaged files, then rerun the numerical proof without network access."""
from pathlib import Path
import hashlib,sys,subprocess,time
root=Path(__file__).resolve().parent.parent
if not __debug__:raise RuntimeError("Enable assertions")
def verify():
    lines=(root/'MANIFEST.sha256').read_text().splitlines()
    seen=set()
    for line in lines:
        digest,name=line.split('  ',1)
        f=root/name
        assert f.is_file() and not f.is_symlink() and root in f.resolve().parents
        assert name not in seen and hashlib.sha256(f.read_bytes()).hexdigest()==digest,name
        seen.add(name)
    assert {'optimum/section.py','optimum/model.py','optimum/certify.py','fold/hints.json','nearby/grid.py','optimum/volume.py'}<=seen
    print('PASS',len(seen),'package file hashes')
def run(*args):
    t=time.monotonic()
    print('Rechecking',' '.join(args),flush=True)
    subprocess.run([sys.executable,'-B','-u','optimum/'+args[0],*args[1:]],cwd=root,check=True)
    print('Completed',' '.join(args),'in',round(time.monotonic()-t,2),'seconds',flush=True)
if __name__=='__main__':
    assert sys.argv[1:] in ([],['--audit'])
    verify()
    run('certify.py')
    run('volume.py')
    if '--audit' in sys.argv:
        run('certify.py','--high-precision')
        run('test_audit/series.py','--all')
        run('normal/audit_others.py')
        run('test_audit/window.py')
    verify()
    print('PASS all requested calculations. Mathematical argument requires separate review.')
