from typing import Sized
import numpy as np

def g(x):
    '''Neutron-Proton pairing interaction strength'''
    res = [1+x]*3 + [1-x]*3
    res = [-i for i in res]
    return res

class HamiltonianCoeffs():
    # TODO ref: replacing all HalmitonianCoeffs by HamiltonianCoeffs
    """
    Autamatically generate coefficients for a NP pairing Hamiltonian in Particle encoding for the given number of qubits

    Args:
        N(int): number of qubits
        gap: energy gap between the blocks
        g(list): two particle coupling
        
    Optional Args:
        E_sp_gs: the lowest energy of a single particle (default 0) 
        i.e. the s.p. energy of the first block

    """

    cell_size = 4
    E_sp_gs = 0 # single particle ground state energy

    def __init__(self, N, gap=1, g=-1, N_part=0, E_sp_gs = None) -> None:
        self.N = N
        self.N_part = N_part
        
        # spl will be i * gap in the ith block
        if E_sp_gs is not None:
            self.E_sp_gs = E_sp_gs

        self.gap = gap
        self.g = g
        
    @property
    def N(self):
        return self.__N
    
    @N.setter
    def N(self, val):
        self.__N =val 
        self.N_cell = val // self.cell_size

    @property
    def gap(self):
        return self.__gap
    
    @gap.setter
    def gap(self, val):
        self.__gap =val 
        self.spl = [self.E_sp_gs + i * val for i in range(self.N_cell) for _ in range(self.cell_size)]
        
    @property
    def g(self):
        return self.__g
    
    @g.setter
    def g(self, g):
        if isinstance(g, Sized):
            # assert len(g) == N, "g must have N elements"
            self.__g = np.array(g)
        elif isinstance(g, (int, float)):
            self.__g = np.ones(6) * g

class SpinHamiltonianCoeffs(HamiltonianCoeffs):
    HamiltonianCoeffs.__doc__
    cell_size = 2

class PairEncHamiltonianCoeffs(HamiltonianCoeffs):
    HamiltonianCoeffs.__doc__
    cell_size = 1
    def __repr__(self):
        return f'HamiltonianCoeffs(N={self.N}, gap={self.gap}, g={self.g}, N_part={self.N_part}, E_sp_gs={self.E_sp_gs})'    
    def _repr_markdown_(self):
        return f'''
qubit number = {self.N}

single particle energy: {self.spl}

interaction constant: {self.g}

Correct Hamming weight: {self.N_part}
'''

