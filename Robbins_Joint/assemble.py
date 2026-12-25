"""Join the 50 binary parts and verify the exact archive before installing it."""
from pathlib import Path
from hashlib import sha256
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

here = Path(__file__).resolve().parent
out = here / 'Robbins_Minimum_Rank_Verification.zip'
expected = '56db205a62b47505cb9500b0b2e3f5f68f388369458c01d5a7ae9cf4d1ba1ed3'
size = 149556981
if out.exists():
    if out.stat().st_size == size and sha256(out.read_bytes()).hexdigest() == expected:
        print('Existing package verified', out.name)
        raise SystemExit
    raise SystemExit('There is another file at the output path. No file has been changed.')
h = sha256()
with NamedTemporaryFile(dir=here, prefix='assembly-', delete=False) as tmp:
    temp = Path(tmp.name)
try:
    with temp.open('wb') as dest:
        for i in range(50):
            name = here / 'package' / f'part-{i:03d}'
            data = name.read_bytes()
            h.update(data)
            dest.write(data)
    if temp.stat().st_size != size or h.hexdigest() != expected:
        raise SystemExit('Size or checksum mismatch. Check that all 50 parts were downloaded as binary data.')
    with ZipFile(temp) as z:
        for stem in ('Robbins_Minimum_Rank', 'Robbins_Numerical_Supplement'):
            for ext in ('.tex','.pdf'):
                name = stem+ext
                if z.read(out.stem+'/'+name) != (here/name).read_bytes():
                    raise SystemExit('Manuscript and package differ: '+name)
        with ZipFile(here / 'Robbins_Verification_Addendum.zip') as revision:
            names = {n for n in z.namelist() if n.startswith(out.stem+'/Revision/')}
            if names != {out.stem+'/'+n for n in revision.namelist()}:
                raise SystemExit('The revision inventories differ.')
            for f in revision.namelist():
                if revision.read(f) != z.read(out.stem+'/'+f):
                    raise SystemExit('The revision files differ: '+f)
    temp.rename(out)
    print('Verified',out.name,size,h.hexdigest())
finally:
    temp.unlink(missing_ok=True)
