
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
    