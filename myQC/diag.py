
import numpy as np
# convert sympy matrix to numpy matrix of complex type
npmat_complex = lambda mat: np.array(mat).astype(np.complex64)
# convert sympy matrix to numpy matrix
# check if the matrix is real
# if it is, convert it to float64
def npmat(mat):

    assert np.all(np.array(mat).astype(np.float64) == np.array(mat)), "Matrix is not real"
    return np.array(mat).astype(np.float64)
    

def diag_op(op, rnd=None):
    "return (eigs, vecs) of the diagonalized operator op"
    try:
        mat = npmat(op)
    except:
        mat = npmat_complex(op)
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