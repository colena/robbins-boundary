"""Reconstruct and validate the joint verification package without network access."""
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

here=Path(__file__).resolve().parent
out=here/'Robbins_Minimum_Rank_Verification.zip'
expected='3ad6cd95836d8724fb97e5c3164deb7c4f3e256bdb44679fecd455d0b4c8df65'
size=149656613

def digest(path):
    h=sha256()
    with path.open('rb') as fh:
        for block in iter(lambda:fh.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()

def verify(path):
    if path.stat().st_size!=size or digest(path)!=expected:
        raise SystemExit('Package size or checksum mismatch. Check the 50 parts and use a clean directory.')
    prefix=out.stem+'/'
    with ZipFile(path) as pkg:
        if len(pkg.namelist())!=len(set(pkg.namelist())):
            raise SystemExit('Duplicate member in package.')
        for stem in ('Robbins_Minimum_Rank','Robbins_Numerical_Supplement'):
            for ext in ('.tex','.pdf'):
                f=stem+ext
                if pkg.read(prefix+f)!=(here/f).read_bytes():
                    raise SystemExit('Paper and package differ at '+f)
        for folder,name in [('Revision','Robbins_Verification_Addendum.zip'),
                             ('Interval_Rule','Robbins_Interval_Rule_Verification.zip')]:
            with ZipFile(here/name) as extra:
                files={p[len(prefix):] for p in pkg.namelist() if p.startswith(prefix+folder+'/')}
                if files!=set(extra.namelist()):
                    raise SystemExit('Different inventory in '+name)
                for f in sorted(files):
                    if pkg.read(prefix+f)!=extra.read(f):
                        raise SystemExit('Archive difference at '+f)
                    if folder=='Interval_Rule' and pkg.read(prefix+f)!=(here/f).read_bytes():
                        raise SystemExit('Working file differs at '+f)
    print('Verified',out.name,size,expected)

if out.exists():
    verify(out)
else:
    with NamedTemporaryFile(dir=here,prefix='assembly-',delete=False) as tmp:
        temp=Path(tmp.name)
    try:
        with temp.open('wb') as dest:
            for i in range(50):
                dest.write((here/'package'/f'part-{i:03d}').read_bytes())
        verify(temp)
        temp.rename(out)
    finally:
        temp.unlink(missing_ok=True)

