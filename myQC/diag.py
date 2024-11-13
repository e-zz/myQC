# try:
#     cupy = __import__("cupy")
#     print(f"cupy is already installed.")
#     import cupy as cp
# except ImportError:
#     cp = None

import numpy as np
# convert sympy matrix to numpy matrix of complex type
npmat_complex = lambda mat: np.array(mat).astype(np.complex64)
# convert sympy matrix to numpy matrix
# check if the matrix is real
# if it is, convert it to float64
def npmat(mat):
    "obsolete"
    n_mat = np.real_if_close(np.array(mat), tol=1e3) # abs_tol = tol * np.finfo(float).eps, which is 2.22e-16 on my machine
    # assert np.all(.astype(np.float64) == np.array(mat)), "Matrix is not real"
    return np.array(n_mat).astype(np.float64)

from myQC.utils import short_timing

@short_timing
def diag_op(op, rnd=None):
    "return (eigs, vecs) of the diagonalized operator op"
    try:
        mat = npmat(op)
    except:
        mat = npmat_complex(op)
    
    # if cp is not None:
    #     print("Using cupy")
    #     if cp.any(cp.iscomplex(mat)):
    #         neig, nvec = cp.linalg.eigh( mat )
    #         if rnd:
    #             return cp.around(neig, rnd), nvec.T
    #         return neig, nvec.T
    neig, nvec = np.linalg.eigh( mat )
    if rnd:
        return np.round(neig, rnd), nvec.T
    return neig, nvec.T

    


def safe_real(data):
    ''' safe real that checks if the array is completely real'''
    if np.all(np.isreal(data)):
        return data.real
    else:
        return data

