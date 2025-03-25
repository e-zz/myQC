
from time import time
from functools import wraps

def timing(f):
    @wraps(f)
    def wrap(*args, **kw):
        ts = time()
        result = f(*args, **kw)
        te = time()
        print("func:%r args:[%r, %r] took: %2.4f sec" % (f.__name__, args, kw, te - ts))
        return result

    return wrap

def short_timing(f):
    @wraps(f)
    def wrap(*args, **kw):
        ts = time()
        result = f(*args, **kw)
        te = time()
        print("func:%r took: %2.4f sec" % (f.__name__, te - ts))
        return result

    return wrap

import os

from pickle import dump, load

def update(data:dict, path):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        print(f"Updating {path} with key = {list(data.keys())}" )
        with open(path, 'rb') as f:
            db = load(f)
            db.update(data)
        with open(path, 'wb') as f:
            dump(db, f)
    else:
        print("Creating a new database " + str(path))
        with open(path, 'wb') as f:
            dump(data, f)

def pk_overwrite(ob, path):
    print("Overwriting the database " + str(path))
    with open(path, 'wb') as f:
        dump(ob, f)


def save(ob, path, key=None):
    if key is not None:
        update({key: ob}, path)
    else:
        update({key: ob}, path)

import os

def data_check_point(data_provider, path, overwrite=False):
    ''' A check_point maker.

    * It store the returned value `data_provider()`  to the path `check_point_path`

    * It controls the update by `overwrite=True`
    
    Use case
    
    '''
    if not overwrite and os.path.exists(path):
        with open(path, 'rb') as f:
            data = load(f)
    else:
        data = data_provider()    
        pk_overwrite( data, path)

    return data

# check linux or windows
from platform import system
from pathlib import Path
import os
home_path = os.path.expanduser("~")

IDENTIFIER = "SEV" if home_path.startswith("/homeijclab") else "LOC"

def WKDIR():
    if system() == 'Windows':
        return Path("C:/Users/zhang/Documents/WorkDir")
    else:
        if IDENTIFIER == "SEV":
            return Path("/homeijclab/jzhang/Documents/")
        else:
            return Path("/home/jzhang-l/WorkDir")
        
def tex_dir():
    if system() == 'Windows':
        return WKDIR() / f"Tex"
    else:
        return WKDIR() / f"tex"

thesis_fig = tex_dir() / "pair_thesis/pic"
def thesis_wktree(branch):
    return tex_dir() / "pair_thesis.worktrees" / branch

thesis_sb_pic = thesis_wktree('sb')


def overleaf_wkdir(proj, fig_dir):
    return tex_dir() / f"overleaf/{proj}/.overleaf/git/{fig_dir}"

def qiskit_wkdir():
    if system() == 'Windows':
        return WKDIR() / "py/Jupyter/wkdir/qiskit"
    else:
        pass

def qc_wkdir():
    if system() == 'Windows':
        return WKDIR() / "py/Jupyter/wkdir/qiskit/pair/wktree/pair_vqe/particle_nuclei"
    else:
        if IDENTIFIER == "SEV":
            return WKDIR() / "pair_vqe"
        else:
            return WKDIR() / "Qiskit_jupyter/pair/wktree/pair_vqe/particle_nuclei/"

def adapt_jl_wkdir():
    if system() == 'Windows':
        return WKDIR() / "jl/ADAPT.jl"
    else:
        return WKDIR() / "Julia/ADAPT.jl"


if __name__ == "__main__":
    print(WKDIR())
    