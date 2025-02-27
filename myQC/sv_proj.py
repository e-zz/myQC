from .spin_isospin_ops import S2, T2, S_z, T_z
from .diag import diag_op
s2_eig = diag_op(S2)
t2_eig = diag_op(T2)
sz_eig = diag_op(S_z)
tz_eig = diag_op(T_z)


import numpy as np
from .sym_calc_header import sv2prob, sv_dict2sv, vec2bit
from qiskit.quantum_info import Statevector as SV

# TODO better way to handle floating point error?
Empty_sv_threshold = 1e-2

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
            self.sv = sv_dict2sv(sv) 
            self._sv_dict = sv
        elif isinstance(sv, (list, tuple, np.ndarray)):
            self.sv = np.array(sv) 
            self._sv_dict = vec2bit(sv)
        elif isinstance(sv, SV):
            raise NotImplementedError('Input sv with type Statevector is not supported yet')
        else:
            raise ValueError("sv must be a dict or a list-like object, instead of ", type(sv))
        
        self.probs = vec2bit(sv2prob(self.sv))    
    
    def sv_dict(self, decimals=None):
        if decimals is not None:
            return {k:v for k,v in self._sv_dict.items() if round(v,decimals)}
        return self._sv_dict

    to_dict = sv_dict

    @property
    def probs(self):
        return self.__probs
    
    @probs.setter
    def probs(self, val):
        self.__probs =val

    def normalize(self):
        # empty check
        if not self.sv.any() or np.linalg.norm(self.sv) < Empty_sv_threshold:
        # if not self.sv.any() :
            return self.__class__(self.sv)
        self.sv /= np.linalg.norm(self.sv)
        return self.__class__(self.sv)

    @property
    def norm(self):
        return np.linalg.norm(self.sv)

    def __repr__(self):
        return f"Statevector: {vec2bit(np.round(self.sv, 4))}"

count = lambda x: x.count("1")

class Statevector_Proj(Statevector):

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

    def P_N(self, N):
        sv_dict = {key: val for key, val in self._sv_dict.items() if count(key) == N}
        if not sv_dict:
            print(f'Got 0-vector after proj to N={N} subspace')
            return self.__class__(self.sv * 0)
        return self.__class__(sv_dict).normalize()

    def __proj(self, eigs, vecs, targ=0):
        proj_c = vecs @ self.sv
        for i, c in enumerate(proj_c):
            if abs(eigs[i] - targ) > 1e-4:
                proj_c[i] = 0

            # ======== print out the projection of each eigenvector
            if abs(eigs[i] - targ) < 1e-4:
                from myQC.sym_calc_header import sv2std
                import numpy as np
                if abs(c) > 1e-4:
                    print(f"{proj_c[i]} * \ket{{ {eigs[i]} }} = {sv2std( np.round(vecs[i], 4))}\n")

        proj_sv = proj_c @ vecs

        return self.__class__(proj_sv).normalize()

    def P_S(self, S=0, M=None):
        """Projection onto S eigen-subspace
        If S=0,  project onto S^2=0 subspace
        If S=1,  project onto S^2=2 subspace
        ...

        """
        sv = self.__proj(*s2_eig, targ=S * (S + 1))

        if M:
            return sv.P_Sz(M)

        return sv

    def P_Sz(self, sz=0):
        """Projection onto S eigen-subspace
        If S=0,

        """
        return self.__proj(*sz_eig, targ=sz)

    def P_Tz(self, tz=0):
        """Projection onto T eigen-subspace
        If T=0,

        """
        return self.__proj(*tz_eig, targ=tz)

    def P_T(self, T=0, M = None):
        """Projection onto T eigen-subspace
        If T=0,

        """
        sv = self.__proj(*t2_eig, targ=T * (T + 1))
        

        if M:
            return sv.P_Tz(M)

        return sv



if __name__ == "__main__":
    import numpy as np

    sv = np.random.rand(256)

    sv = sv / np.linalg.norm(sv)
    sv = Statevector_Proj(sv)
    sv = sv.P_N(4)
    print(type(sv), sv.norm, sv.sv_dict())
