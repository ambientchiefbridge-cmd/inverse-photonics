"""Audit the Git index and local LFS objects, including files added with -f."""
from pathlib import Path, PurePosixPath
import hashlib
import os
import re
import subprocess
import sys

LIMIT = 5_000_000
HEADER = b'version https://git-lfs.github.com/spec/v1'
LFS = re.compile(re.escape(HEADER) + rb'\noid sha256:([0-9a-f]{64})\nsize (0|[1-9][0-9]*)\n')
BLOCK_DIRS = {'.deps','.venv','.ruff_cache','__pycache__','.pytest_cache','tmp','scratch','.cache'}
BLOCK_EXT = {'.zip','.pkl','.pyc','.pyo','.log','.npy','.chk','.tmp'}

def forbidden(path):
    path = path.lower()
    p = PurePosixPath(path)
    return (bool(set(p.parts) & BLOCK_DIRS) or p.suffix in BLOCK_EXT
            or path.startswith(('work/', 'tools/')))

def verify_lfs(blob, media):
    pointer = LFS.fullmatch(blob)
    if pointer is None:
        return 'noncanonical or missing LFS pointer'
    oid = pointer[1].decode('ascii')
    size = int(pointer[2])
    path = media / oid[:2] / oid[2:4] / oid
    if not path.is_file():
        return 'missing LFS object (run git lfs pull)'
    if path.stat().st_size != size:
        return 'LFS object size mismatch'
    with path.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest() != oid:
            return 'LFS object SHA-256 mismatch'
    return None

def git(root, *args, data=None):
    return subprocess.run(['git',*args],cwd=root,input=data,stdout=subprocess.PIPE,check=True).stdout

def audit(root):
    raw=git(root,'ls-files','--stage','-z')
    issues=[]
    entries=[]
    for record in raw.split(b'\0')[:-1]:
        meta,path=record.split(b'\t',1)
        mode,oid,stage=meta.split()
        if mode not in (b'100644',b'100755') or stage!=b'0':
            issues.append(f'unsupported mode or unresolved index entry {os.fsdecode(path)!r}')
        else:
            entries.append((path,oid))
    if not entries:
        return issues+['empty index']
    attrs=git(root,'check-attr','--cached','-z','--stdin','filter',
              data=b''.join(p+b'\0' for p,_ in entries)).split(b'\0')
    filters=dict(zip(attrs[::3],attrs[2::3]))
    sizes=git(root,'cat-file','--batch-check=%(objectsize)',
              data=b''.join(oid+b'\n' for _,oid in entries)).splitlines()
    if len(sizes)!=len(entries):
        raise RuntimeError('missing index objects')
    media=None
    for (p,oid),sz in zip(entries,sizes):
        name=os.fsdecode(p)
        if forbidden(name):
            issues.append(f'{name!r} forbidden scratch or cache path')
        if int(sz)>LIMIT:
            issues.append(f'{name!r} raw Git blob of {int(sz)} bytes exceeds {LIMIT}')
            continue
        wants=filters[p]==b'lfs'
        if int(sz)>1024:
            if wants:issues.append(f'{name!r} LFS file staged as raw data')
            continue
        blob=git(root,'cat-file','blob',oid.decode())
        if wants:
            if media is None:
                env=git(root,'lfs','env').decode('utf8')
                media=Path(next(s.split('=',1)[1] for s in env.splitlines() if s.startswith('LocalMediaDir=')))
            error=verify_lfs(blob,media)
            if error:issues.append(f'{name!r} {error}')
        elif blob.startswith(HEADER):
            issues.append(f'{name!r} pointer lacks LFS attribute')
    return issues

if __name__=='__main__':
    errors=audit(Path(__file__).resolve().parent)
    if errors:
        print(*errors,sep='\n',file=sys.stderr)
        sys.exit(1)
    print('Git index and all referenced LFS object sizes and SHA-256 digests verified.')
