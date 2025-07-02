
# %%
import scipy.sparse as sp
import numpy as np

def subspace_basis_labels(N_occu, N_sites):
    '''Get bitstring of subspace basis labels'''
    assert N_occu <= N_sites, f'Particle number {N_occu} larger than sites number {N_sites}.'
    if N_occu == N_sites:
        return ['1'*N_occu]
    if N_occu == 0:
        return ['0'*N_sites]
    return ['1'+i for i in subspace_basis_labels(N_occu-1, N_sites-1)] + ['0'+i for i in subspace_basis_labels(N_occu, N_sites-1)]
    
def subspace_basis(N_occu, N_sites):
    '''Get bitstring and number of subspace basis labels'''
    labels = subspace_basis_labels(N_occu, N_sites)
    num = [int(i,2) for i in labels]
    return labels, num

def nucl_subspace_basis(Nn, Np, N_sites):
    '''Get bitstring and number of subspace basis labels.
    Warning: assuming a layout of 
    ```
    n n p p | n n p p | ... 
    ```
    As a result, the total sites number of neutron is 

    N_sites // 2

    '''
    assert N_sites>=4, 'At least 4 qubits are used.'
    assert Nn<=N_sites//2, f'Wrong number: {Nn} > {N_sites}//2'
    assert Np<=N_sites//2, f'Wrong number: {Np} > {N_sites}//2'
    n_labels = subspace_basis_labels(Nn, N_sites//2)
    p_labels = subspace_basis_labels(Np, N_sites//2)
    
    reorder = [[i+j,i+j+1] for i in range(0,N_sites//2,2) for j in (0,N_sites//2) ]
    reorder = sum(reorder,[])

    labels = []
    for n_label in n_labels:
        for p_label in p_labels:
            # label = np.array(['x']*N_sites)
            # label[n] = n_label
            label = n_label + p_label
            label = ''.join(label[i] for i in reorder)
            labels.append(label)
    num = [int(i,2) for i in labels]
    return labels, num


def H_sub(Hmat, bitstrings):
    sub_dim = len(bitstrings)
    H_sub = np.zeros((sub_dim,sub_dim))
    bitstrings = np.array(bitstrings)
    indices = np.ix_(bitstrings, bitstrings)
    
    if isinstance(Hmat, sp.csr_matrix):
        H_sub = Hmat[indices].toarray()
    else:
        H_sub = Hmat[indices]
    
    H_sub[abs(H_sub) < 1e-10] = 0 # truncate small values
    return H_sub

def H_in_subspace(H, N_occu, N_sites):
    'Generate subspace H'
    labels, num = subspace_basis(N_occu, N_sites)
    sub_H = H_sub(H, num) 
    return (labels,num), sub_H

def enlarge_subspace_vector(vecs, bitstrings, NFull):
    '''

    bitstrings: allowed subspace indexes

    NFull: full size of the vector

    '''
    NSub = len(bitstrings)
    new_vecs = np.zeros((NSub, NFull))
    bitstrings = np.array(bitstrings)
    
    # TODO CHK np.ix_(bitstrings, np.arange(NSub))
    indices = np.ix_(np.arange(NSub), bitstrings)
    
    new_vecs[indices] = vecs
    return new_vecs



from .diag import ExactDiagnalizer
class SubspaceDiagonalizer(ExactDiagnalizer):
    '''
    
    H: subspace H
    
    '''

    def __init__(self, H, A=None):
        # if not isinstance(H, np.array):
        #     H = H.to_matrix()
        super().__init__(H)
        self.Nsites = self.nq
        self._H = H
        self.labels = []
        self.indx = []
        
        if A is not None:
            self.A = A
    
    def solve_and_enlarge(self):
        es, evs = self.solve()
        evs = enlarge_subspace_vector(evs, self.indx,self.dim)
        self.eigenvalues, self.eigenstates = es, evs
        
        return es, evs

    
    @property
    def A(self):
        '''Total particle number'''
        return self.__A
    
    @A.setter
    def A(self, val):
        self.__A =val
        self.labels, self.indx = subspace_basis(val, self.Nsites)
    
    # def solve(self):
    #    return np.linalg.eig(self.H)
        
    @property
    def FullH(self):
        return self._H
    
    @property
    def H(self):
        return H_sub(self._H, self.indx)     

    @H.setter
    def H(self, val):
        self._H =val
    
class NuclearSubspaceDiagonalizer(SubspaceDiagonalizer):
    # TODO: Use Nn and Np ?
    def __init__(self, H, Nn=None, Np=None):
        
        super().__init__(H, A=None)
        
        self.labels, self.indx = nucl_subspace_basis(Nn,Np,self.Nsites)
        
    
    @property
    def A(self):
        return self.__A
    
    @A.setter
    def A(self, val):
        self.__A =val
    

# %%
if __name__ == "__main__":
    
    from plot_ansatz_eigen_decom import db_H

    import pickle as pk
    # from ADAPTNucl import *
    from myQC.utils import save, qc_wkdir

    data_path = qc_wkdir() / 'notebook/data'

    with open(data_path / f"thesis_Hvars.pickle", "rb") as f:
        db = pk.load(f)
        
    Hmat = db_H(db,'QEB_Double-AlikeOnly-000010011111-deg').to_matrix()

    # %%
    
    from myQC import SV   

    def check_indx():
        from myQC.encodes_convert import i2b
        solver = SubspaceDiagonalizer(Hmat, 
                                     A=4
                                     )
        print(
            [i2b(i).count('1') for i in solver.indx]
        )

    solver = SubspaceDiagonalizer(Hmat, 
                                 A=4
                                 )

    def check_enlarge():
        solver = SubspaceDiagonalizer(Hmat, A=4)
        es, evs = solver.solve()
        evs = enlarge_subspace_vector(evs, solver.indx,solver.dim)
        i = 6
        print(
            es[i],
            SV(evs[i]).to_dict(decimals=3)
        )
        
    check_enlarge()
    
    # %%
    def check_solve_enlarge():
        solver = NuclearSubspaceDiagonalizer(Hmat, Nn=2, Np=2)
        es, evs = solver.solve_and_enlarge()
        
        i = 0
        print(
            es[i],
            SV(evs[i]).to_dict(decimals=3)
        )
        
        
    check_solve_enlarge()


    # print(
    # solver.Nsites
    # )
    # subspace_basis(4, solver.Nsites)

    # es, evs = subspace_diag(Hmat, 4, 8)
    # es, evs = solver.solve()
    
    # print(
    #     'number of subspace eigenstates',
    #     len(evs)
    # )
    
    # print(
    #     'number of subspace allowed index',
    #     len(solver.indx)
    # )
    # SV(evs[3]).to_dict(decimals=3)
    