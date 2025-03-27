from .spin_isospin_ops import S2, T2, S_z, T_z
from .diag import diag_op
s2_eig = diag_op(S2)
t2_eig = diag_op(T2)
sz_eig = diag_op(S_z)
tz_eig = diag_op(T_z)

null_sv = lambda num_qubits: sv_dict2sv({'0'*num_qubits: 1})

import numpy as np
from .sym_calc_header import sv2prob, sv_dict2sv, vec2bit
from qiskit.quantum_info import Statevector as SV

# TODO better way to handle floating point error?
Empty_sv_threshold = 1e-15

# TODO consider removing Statevector? or use qiskit.statevector as the main workhorse
class Statevector:
    '''A wrapper class for statevector (dict, list/array or qiskit.statevector )
    
    Args:
        sv: statevector in dict, list/array or qiskit.statevector 
    
    Props:

        probs: probability (To be refactored with qiskit.Statevector). Probability can be overwritten manually by assignment.
        
        norm: 

    Methods:

        
        normalize: return a new Statevector that is normalized.
        

    '''
    def __init__(self, sv):
        if isinstance(sv, dict):
            # print("Statevector: sv is a dict." )
            # print(type(sv))
            self.sv = SV(sv_dict2sv(sv))
            self._sv_dict = sv
        elif isinstance(sv, (list, tuple, np.ndarray)):
            self.sv = SV(np.array(sv))
            self._sv_dict = vec2bit(sv)
        elif isinstance(sv, SV):
            self.sv = sv
            self._sv_dict = sv.to_dict()
        else:
            raise ValueError("sv must be a dict or a list-like object, instead of ", type(sv))
        
        self.num_qubits = self.sv.num_qubits
        
        # self.probs = vec2bit(sv2prob(self.sv))    
        self.probs = self.sv.probabilities_dict()
    
    def sv_dict(self, decimals=None):
        if decimals is not None:
            return {k:v for k,v in self._sv_dict.items() if round(v,decimals)}
        return self._sv_dict

    to_dict = sv_dict
    
    @property
    def data(self):
        return self.sv.data
    

    @property
    def probs(self):
        return self.__probs
    
    def expectation_value(self,*args,**kwargs):
        return self.sv.expectation_value(*args,**kwargs)
    
    @probs.setter
    def probs(self, val):
        self.__probs =val

    # TODO refa normalize
    def normalize(self):
        # empty check
        norm = self.norm 
        print(norm)
        if norm < Empty_sv_threshold:
            print(f"Norm after Projection is {norm}, too small and disregarded")
            return self.__class__(null_sv(self.num_qubits))

        return self.__class__(self.data/norm)

    @property
    def norm(self):
        return np.linalg.norm(self.data)

    def __repr__(self):
        return f"Statevector: {vec2bit(np.round(self.data, 4))}"

count = lambda x: x.count("1")

from .opflow import op_num_neutron, op_num_proton, op_num 
count_nn = lambda Nb: np.diag(op_num_neutron(Nb).to_matrix())
count_np = lambda Nb: np.diag(op_num_proton(Nb).to_matrix())
count_a = lambda Nb: np.diag(op_num(Nb).to_matrix())
class Number_Proj():
    ''' Warning: the sv after projection is NOT NORMALIZED
    
    Props:

        Nn: Target neutron number
        Np: Target proton number
        
        vec_nn: The basis counting each element's hamming weight on neutron bits
        vec_np: The basis counting each element's hamming weight on proton bits
        
        Nn_projector: A vector of 0 or 1. It's a mask vector for projection onto the good neutron number subspace. Similar to `vec_nn` but only non-zero where `vec_nn[i] == self.Nn`
        Np_projector: A vector of 0 or 1. Similar to `self.Nn_projector` but for proton bits.    
    
    Methods

    
        proj_mask: projection mask vector 
    '''

    def __init__(self, num_blocks, Nn=None, Np=None):
        self.vec_nn = count_nn(num_blocks)
        self.vec_np = count_np(num_blocks)
        
        self.Nn_projector = None
        self.Np_projector = None
        
        self.vec_a = count_a(num_blocks)

        self.__Nn = Nn
        self.__Np = Np
        self.proj_array = None
        if Nn and Np:
            self.proj_array = self.proj_mask(Nn=Nn, Np=Np)


    @property
    def Nn(self):
        'Target Neutron number'
        return self.__Nn
    
    @Nn.setter
    def Nn(self, val):
        self.__Nn =val
        if self.__Np is not None:
            self.A = self.__Nn + self.__Np
        self.Nn_projector = (self.vec_nn==val).astype(int)
        

    @property
    def Np(self):
        'Target Proton number'
        return self.__Np
    
    @Np.setter
    def Np(self, val):
        self.__Np =val
        if self.__Nn is not None:
            self.A = self.__Nn + self.__Np
        self.Np_projector = (self.vec_np==val).astype(int)

    @property
    def A(self):
        if self.__A is None:
            self.__A = self.Nn + self.Np
        return self.__A
    
    @A.setter
    def A(self, val):
        self.__A =val
        # self.A_projector = (self.vec_a==val).astype(int)
    
    def proj_mask(self, Nn=None, Np=None, A=None):
        if Nn is not None:
            self.Nn = Nn
        if Np is not None:
            self.Np = Np
        if A is not None:
            return self.Tot_proj_mask(A)
        
        assert Nn and Np, f'Error: Projection fail: Nn={Nn}, Np={Np}'
        
        vec_filter = np.logical_and(self.Nn_projector, self.Np_projector)
        
        return vec_filter

    def proj(self, sv: np.ndarray, renormalize = False):
        "Return re-normalized projected state-vector"
        # TODO check the np and nn of self.proj_array.
        res = sv * self.proj_array
        if renormalize:
            res = res / np.linalg.norm(res)
        return res
    
class Tot_Number_Proj(Number_Proj):

    def __init__(self, num_blocks, Nn=None, Np=None):
        super().__init__(num_blocks, Nn, Np)

        if Nn and Np:
            self.proj_array = self.Tot_proj_mask()

    @property
    def A(self):
        if self.__A is None:
            self.__A = self.Nn + self.Np
        return self.__A
    
    @A.setter
    def A(self, val):
        self.__A =val
        self.A_projector = (self.vec_a==val).astype(int)

    def Tot_proj_mask(self):
        return self.A_projector


class Statevector_Proj(Statevector):
    computational_basis = { }
    N_proj:Number_Proj = None
    Nn, Np = None, None
    A = None
    A_proj:Number_Proj = None
    def __init__(self, sv=None, probs=None):
        """If probs is given, sv is ignored. And Statevector_Prob is degenerated as a Dict()"""

        # self.super().__init__(sv)
        # init super class
        if probs:
            self.probs = probs
        else:
            super().__init__(sv)
    
    def check_N(self, N):
        for key, val in self._sv_dict.items():
            print(key, count(key), N, count(key)==N)
            if count(key) == N:
                print(key, val)

    def P_A(self, A, renorm = True):
        'Total particle number projection'
        # TODO ref by using x.bit_count() method
        if Statevector_Proj.A_proj is None or (A != Statevector_Proj.A) :
            Statevector_Proj.A_proj = Tot_Number_Proj(self.sv.num_qubits // 4, A-1, 1)
            Statevector_Proj.A = A

        proj_sv = Statevector_Proj.A_proj.proj(self.sv.data, renormalize=False)

        res = self.__class__(proj_sv)
        if renorm:
            return res.normalize()
        return res

    def P_N(self, Nn, Np,renorm=True):
        # TODO ref by using x.bit_count() method
        if Statevector_Proj.N_proj is None or (Nn != Statevector_Proj.Nn) or (Np != Statevector_Proj.Np):
            Statevector_Proj.N_proj = Number_Proj(self.sv.num_qubits // 4, Nn, Np)
            Statevector_Proj.Np = Np
            Statevector_Proj.Nn = Nn

        proj_sv = Statevector_Proj.N_proj.proj(self.sv.data, renormalize=False)
            # print(f'Got 0-vector after proj to N={N} subspace')
            # return self.__class__(null_sv(N))
        res = self.__class__(proj_sv)
        if renorm:
            return res.normalize()
        return res


    def __proj(self, eigs, vecs, targ=0, sym = None,renorm=True):
        proj_c = vecs @ self.data
        for i, c in enumerate(proj_c):
            if abs(eigs[i] - targ) > 1e-4:
                proj_c[i] = 0

            # ======== print out the projection of each eigenvector
            if abs(eigs[i] - targ) < 1e-4:
                from myQC.sym_calc_header import sv2std
                import numpy as np
                if abs(c) > 1e-4:
                    print(f"{proj_c[i]:.3f} * \ket{{ {sym if sym is not None else ''} {eigs[i]} }} = {sv2std( np.round(vecs[i], 4))}\n")

        proj_sv = proj_c @ vecs

        res = self.__class__(proj_sv)
        if renorm:
            return res.normalize()
        return res

    def P_S(self, S=0, M=None, renorm=True):
        """Projection onto S eigen-subspace
        If S=0,  project onto S^2=0 subspace
        If S=1,  project onto S^2=2 subspace
        ...

        """
        sv = self.__proj(*s2_eig, targ=S * (S + 1), sym='S2', renorm=renorm)

        if M:
            return sv.P_Sz(M, renorm=renorm)

        return sv

    def P_Sz(self, sz=0, renorm=True):
        """Projection onto S eigen-subspace
        If S=0,

        """
        return self.__proj(*sz_eig, targ=sz, sym='Sz',renorm = renorm)

    def P_Tz(self, tz=0,renorm=True):
        """Projection onto T eigen-subspace
        If T=0,

        """
        return self.__proj(*tz_eig, targ=tz, sym='Tz',renorm=renorm)

    def P_T(self, T=0, M = None,renorm=True):
        """Projection onto T eigen-subspace
        If T=0,

        """
        sv = self.__proj(*t2_eig, targ=T * (T + 1), sym='T2',renorm=renorm)
        

        if M:
            return sv.P_Tz(M,renorm=renorm)

        return sv



if __name__ == "__main__":
    import numpy as np

    sv = np.random.rand(256)

    sv = sv / np.linalg.norm(sv)
    sv = Statevector_Proj(sv)
    sv = sv.P_N(4)
    print(type(sv), sv.norm, sv.sv_dict())
