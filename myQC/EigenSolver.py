from .diag import ExactDiagnalizer, hamming_weight
from qiskit.quantum_info import SparsePauliOp, Statevector
import numpy as np


class ProjDiagnalizer(ExactDiagnalizer):
    N_err = 1e-2 # error for particle number projection

    # def _proj(self, **kwargs):
    #     pass

    def solve_in_subspace(self, **kwargs):
        """Return `[eigenvalues, eigenstates]` in the subspace of interest"""
        return self._proj(**kwargs)

class TotalProjDiagnalizer(ProjDiagnalizer):
    ''' Particle number projection for Spin system
    Pairing encoding is assumed.

    By setting `qubit2particle` to 2, the number operator is defined as the number of particles in the system.
    
    ```
        solver = TotalProjDiagnalizer(H) # H is an np.array or np.matrix

        solver.solve() # generates solver.eigvalues and solver.eigenstates
        
        # solve again but in total number n=2 subspace (by filtering out those with wrong part. num.) 
        solver.solve_in_subspace(n = 2) 

    ```

    '''

    qubit2particle = 1

    def __init__(self, H):
        super().__init__(H)
        self.op_N = hamming_weight(self.nq)*self.qubit2particle  # number operator in SparsePauliOp
        self.mat_N = self.op_N.to_matrix() # number operator in matrix form
    
    def _sv_N(self, sv):
        return sv.expectation_value(self.op_N).real

    def _arr_N(self, arr):
        return np.dot(arr.conj(), self.mat_N @ arr).real
    
    def _count(self, vec):
        if isinstance(vec, np.ndarray):
            return self._arr_N(vec)
        elif isinstance(vec, Statevector):
            return self._sv_N(vec)

    
    def _total(self, n: int):
        """Project to the subspace of particle number given"""
        spectrum = []
        eigv = []
        for e, v in zip(self.eigenvalues, self.eigenstates):
            if abs(self._count(v) - n) < self.N_err:
                spectrum.append(e)
                eigv.append(v)
        return spectrum, eigv
    
    def _proj(self, n: int, ground_state_only=False):
        return self._total(n)

    def solve_in_subspace(self, **kwargs):
        return self._total(**kwargs)


from functools import lru_cache

class NuclProjDiagnalizer(TotalProjDiagnalizer):
    """Project to the subspace of given Neutron and Proton number 
    Fermions-to-qubits encoding is assumed
    """
    
    def __init__(self, H):
        super().__init__(H)
        self.op_N = hamming_weight(self.nq)  # number operator in SparsePauliOp

    @lru_cache()
    def _N_counting(self, part):
        from myQC.sv import count
        if part == "N":
            return np.diag([count(format(i, f'0{self.nq}b'), 'N') for i in range(2**self.nq)])
        if part == "P":
            return np.diag([count(format(i, f'0{self.nq}b'), 'P') for i in range(2**self.nq)])
        # if part == "All":
        #     return self._N_counting("N"), self._N_counting("P")

    def N_type_counter(self, sv, typ):
        return  sv.conjugate().T @ self._N_counting(typ) @ sv

    def solve_in_subspace(self, n: int, p: int, ground_state_only=False, target_sv = None):
        '''
        Args:

            n(int): subspace neutron number

            p(int): subspace proton number
        
        Optional:

            ground_state_only (default `False`): return the first ground state found

            target_sv (def. `None`): target statevector.
                When given, we assume the target_sv is already a good approximation to gs.
                Two cases not considered: 
                * target_sv is excited state (return false gs); 
                * target_sv is not superposition of degenerate gs.

                If not found, the optimal state is returned 

        '''
        # TODO in N mode, compare the s, t, and so on with the initial state to pin down the best guess of gs
        es, vs = self.eigenvalues, self.eigenstates

        # Assuming the target_sv is the gs.
        # Two cases not considered: target_sv is excited state (return false gs); target_sv is not superposition of degenerate gs
        Nn = vs.conjugate() @ self._N_counting("N") @ vs.T
        Np = vs.conjugate() @ self._N_counting("P") @ vs.T
        ind = np.where((abs(Nn-n) < self.N_err) & (abs(Np-p) < self.N_err))[0]
        re_e = es[ind]
        re_sv = vs[ind]
        
        if ground_state_only:
            return re_e[0], re_sv[0]
        
        if target_sv is not None:
            fide = np.abs( re_sv @ target_sv)
            
            anchor_fid, anchor_index = fide.max(), fide.argmax()
            anchor_state, anchor_energy = vs[anchor_index], es[anchor_index]
            print("anchor_fid", anchor_fid, "anchor_energy", anchor_energy)
            if anchor_fid > 0.99:
                return [anchor_energy], [Statevector(anchor_state)]
            
        return re_e, re_sv

if __name__ == "__main__":
    pass