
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
def WKDIR():
    if system() == 'Windows':
        return Path("C:/Users/zhang/Documents/WorkDir")
    else:
        return Path("/home/jzhang-l/WorkDir")

def overleaf_wkdir(proj, fig_dir):
    if system() == 'Windows':
        return WKDIR() / f"Tex/overleaf/{proj}/.overleaf/git/{fig_dir}"
    else:
        return WKDIR() / f"tex/overleaf/{proj}/.overleaf/git/{fig_dir}"

def qc_wkdir():
    if system() == 'Windows':
        return WKDIR() / "QuantumComputing"
    else:
        return WKDIR() / "Qiskit_jupyter/pair/wktree/pair_vqe/particle_nuclei/"


if __name__ == "__main__":
    print(WKDIR())
    