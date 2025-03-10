# A set of commonly used neutron-proton pairing Hamiltonians
# Dependency: myQC.HCoeffs

from .HCoeffs import HamiltonianCoeffs

# ------- user defined
n_blocks = 2
n_n = 1
x = 1
C = 10
# -------
N = 4*n_blocks
gx_coeff = lambda x: HamiltonianCoeffs(N, g=g(x), E_sp_gs = 0)
n_p = n_n

def g(x):
    '''Neutron-Proton pairing interaction strength'''
    res = [1+x]*3 + [1-x]*3
    res = [-i for i in res]
    return res

coeff = gx_coeff(x)

def H_NP_pairing(x=None, Nb=None, E_sp_gs = 0, **kwargs):

    return HamiltonianCoeffs(N, E_sp_gs=E_sp_gs, **kwargs)


two_blocks_spin_triplet_coeff = HamiltonianCoeffs(N, g= g(-1), E_sp_gs = 0)
two_blocks_spin_singlet_coeff = HamiltonianCoeffs(N, g= g(1), E_sp_gs = 0)


from pair import HamiltonianCoeffs, g, H
class system:
    '''
        "system": {
            "n_blocks": n_blocks,
            "n_n": n_n,
            "n_p": n_p,
            "gap": gap,
            "x": x,
        },
    '''
    cell_size = 4
    coeff_type = HamiltonianCoeffs
    def __init__(self, n_blocks, n_n, n_p, gap, x, E_sp_gs = 0):
        self.n_blokcs = n_blocks 
        self.N = self.cell_size * n_blocks
        self.n_n = n_n 
        self.n_p = n_p 
        self.gap = gap
        self.x = x
        self.E_sp_gs = E_sp_gs

    def get_H(self, **kwargs):
        '''Fast factory of H'''
        self.coeffs = self.coeff_type(self.N, g=g(self.x), gap=self.gap, E_sp_gs=self.E_sp_gs)
        self.H = H(self.coeffs)
        return self.H
    
