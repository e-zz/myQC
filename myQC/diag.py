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

class _EigenSolver:
    def __init__(self, H):
        if not isinstance(H, np.ndarray):
            raise ValueError("H must be a numpy array")
        self.H = H
        self.dim = H.shape[0]
        self.nq = int(np.log2(self.dim))

    def solve(self):
        pass

    def get_eigenvalues(self):
        pass

    def get_eigenstates(self):
        pass

    def get_ground_state(self):
        pass

    def get_ground_state_energy(self):
        pass

import numpy as np

# TODO fix typo in name -> ExactDiagonalizer
class ExactDiagnalizer(_EigenSolver):

    def _diag(self):
        return np.linalg.eigh(self.H)

    def _solve(self):
        self.eigenvalues, self.eigenstates = self._diag()
        self.eigenstates = self.eigenstates.T
        return self.eigenvalues, self.eigenstates
    
    def solve(self):
        return self._solve()

    def get_eigenvalues(self):
        return self.eigenvalues

    def get_eigenstates(self):
        return self.eigenstates

    def get_ground_state(self):
        return self.eigenstates[:,0]

    def get_ground_state_energy(self):
        return self.eigenvalues[0]

from qiskit.quantum_info import SparsePauliOp, Statevector

def hamming_weight(N):
    """
    hamming_weight operator for N qubits
    """
    return SparsePauliOp.from_sparse_list([("I", [0], N)] + [("Z", [i], -1) for i in range(N)], num_qubits=N)  / 2


from math import log2
def solve_exact_spec(H_mat, nn_expect = 10):
    '''Obsolete. Use myQC.EigenSolver.TotalProjDiagnalizer instead'''
    dim = H_mat.shape[0] 
    op_N = hamming_weight(int(log2(dim)))
    mat_N = op_N.to_matrix()
    sv_N = lambda i: i.expectation_value(op_N).real
    arr_N = lambda i: np.dot(i.conj(), mat_N @ i).real

    v_gs = None
    spectrum_exact = []
    for e, v in zip(*diag_op(H_mat)):
        nn =  arr_N(v)
        if abs(nn - nn_expect) < 1e-2:
            print(f"eigenvalue: {e}, <N>: {nn}, v: {Statevector(v).to_dict()}")
            spectrum_exact.append((e, Statevector(v)))
            # spectrum_exact.append(e)
            
            if v_gs is None:
                v_gs = v
    return spectrum_exact, v_gs

def safe_real(data):
    ''' safe real that checks if the array is completely real'''
    if np.all(np.isreal(data)):
        return data.real
    else:
        return data

