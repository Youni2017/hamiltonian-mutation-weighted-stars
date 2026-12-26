# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Check records and optionally reproduce them in a disposable directory."""
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
import json,shutil,subprocess,sys,hashlib

home=Path(__file__).resolve().parent
tasks={'witnesses':'witnesses','mixed_tests':'mixed','separation_tests':'separation','intermediate':'intermediate',
       'profile_star':'profile','cluster_checks':'cluster','distance_checks':'shorter','matching_checks':'matching'}

snapshots=json.loads((home/'records.json').read_text())
def read(name):
    return snapshots[name]

def records():
    w=read('witnesses')
    assert (w['trials'],w['balanced'],w['near'])==(1071,138,33)
    assert len(w['small'])==8
    s=read('separation')
    assert (s['cuts'],s['two_return_words'],s['only_minus'])==(12000,9465,2222)
    m=read('mixed')
    assert (m['trials']['trials'],m['trials']['prefixes_checked'],m['trials']['two_extra_checked'])==(12000,4000,2000)
    assert len(m['search'])==60 and sum(t['tour_calls'] for t in m['search'])==5810
    z=read('intermediate')
    assert Counter((t['n'],t['p'],t['d']) for t in z)==Counter({(7,2,5):2,(8,2,5):2,(9,3,5):2,(11,3,8):2,(11,4,7):2})
    checks=read('cluster')
    assert checks['seeds']==6500 and checks['norms']==13953
    prof=read('profile')
    assert sum(prof['counts'].values())==1287 and prof['labeled']==sum(range(7,18))+22+29
    low=read('shorter')
    assert len(low)==108 and sum(t['stats']['nodes'] for t in low)==54745
    pairs=read('matching')
    assert sum(t[e]['orders'] for t in pairs for e in ('e0','e1'))==247572
    assert sum(t[e]['no_matching'] for t in pairs for e in ('e0','e1'))==54674
    print('Recorded totals agree.',flush=True)
    manifest=home/'SHA256SUMS'
    if not manifest.is_file():
        print('SHA256SUMS absent. File integrity was not checked.',flush=True)
        return
    names=set()
    for row in manifest.read_text().splitlines():
        checksum,name=row.split(maxsplit=1)
        if name in names or Path(name).name!=name:
            raise ValueError(f'Invalid manifest entry {name}')
        if hashlib.sha256((home/name).read_bytes()).hexdigest()!=checksum:
            raise ValueError(f'Checksum mismatch for {name}')
        names.add(name)
    if not names:
        raise ValueError('Empty SHA256SUMS manifest')
    print(f'Validated {len(names)} files listed in SHA256SUMS.',flush=True)

def rerun():
    with TemporaryDirectory() as d:
        target=Path(d)
        (target/'audit').mkdir()
        for t in tasks:shutil.copy(home/f'{t}.py',target)
        for t,name in tasks.items():
            subprocess.run([sys.executable,'-B',f'{t}.py'],cwd=d,check=True,stdout=subprocess.DEVNULL)
            assert read(name)==json.loads((target/'audit'/f'{name}.json').read_text())
            print(name,'reproduced',flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    if sys.argv[1:] not in ([],['records']):raise SystemExit('python3 -B verify.py [records]')
    records()
    if len(sys.argv)==1:rerun()
