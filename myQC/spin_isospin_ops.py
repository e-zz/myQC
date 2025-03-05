from .gates import *
from .sym_calc_header import *


iiii = tp(ii,ii,ii,ii)


# splus = tp(ii, Qp, z , z @ Qm ) + tp(Qp, z , z @ Qm , ii)
splus = tp( Qp ,  Qm , ii , ii  ) + tp(  ii , ii , Qp,  Qm  )
Splus = tp(splus, iiii) + tp(iiii, splus)

splus = mat(splus) 
Splus = mat(Splus)

sminus = tp( Qm ,  Qp , ii , ii  ) + tp(  ii , ii , Qm ,  Qp  )
# sminus = np.matrix(splus.tolist()).conj().T
Sminus = tp(sminus, iiii) + tp(iiii, sminus)

sminus = mat(sminus)
Sminus = mat(Sminus)

s_x = (sminus+splus)/2
s_y = 1j*(sminus-splus)/2

S_x = (Sminus+Splus)/2
S_y = 1j*(Sminus-Splus)/2
# s_zd = (0 0 )
#        (0 -1)
s_zd = mat( [[0,0], [0, -1/2]] ) # down = 0,2 for spin
s_zd = [[ii]*i + [s_zd] + [ii]*(3-i) for i in (0, 2)]
s_zu = mat( [[0,0], [0, 1/2]] ) # up = 1,3 for spin
s_zu = [[ii]*i + [s_zu] + [ii]*(3-i) for i in (1, 3)]
s_z = sum([np.matrix(tp(*i).tolist()) for i in (s_zd + s_zu)])

s_z = mat(s_z)
S_z = tp(s_z, iiii) + tp(iiii, s_z)


# S2 = tp(s2, iiii) + tp(iiii, s2) + 2*( tp(s_x, s_x) + tp(s_y, s_y) + tp(s_z, s_z))
S2 = S_x**2 + S_y**2 + S_z**2 

tplus = tp( ii , Qp @ z , z , Qm ) + tp( Qp @ z , z , Qm , ii)
tminus = np.matrix(tplus.tolist()).conj().T
t_x = (tminus+tplus)/2
t_y = 1j*(tminus-tplus)/2

t_zd = mat( [[0,0], [0,1/2]] ) # down = 2,3 for isospin
t_zd = [[ii]*i + [t_zd] + [ii]*(3-i) for i in (2, 3)]
t_zu = mat( [[0,0], [0,-1/2]] ) # up = 0,1 for isospin
t_zu = [[ii]*i + [t_zu] + [ii]*(3-i) for i in (0, 1)]
t_z = sum([np.matrix(tp(*i).tolist()) for i in (t_zd + t_zu)])
t2 = t_x**2 + t_y**2 + t_z**2

t_z = mat(t_z)
T_z = tp(t_z, iiii) + tp(iiii, t_z)

T2 = tp(t2, iiii) + tp(iiii, t2) + 2*( tp(t_x, t_x) + tp(t_y, t_y) + tp(t_z, t_z))

if __name__ == "__main__":
    from .diag import diag_op
    print(diag_op(S2))
    print(diag_op(T2))

    s_eigs, s_vecs = diag_op(S2)
    S = 0
    sv = s_vecs[1] + s_vecs[3]
    proj_c =  s_vecs @ sv
    for i, c in enumerate(proj_c):
        if s_eigs[i] != S:
            proj_c[i] = 0
    
    print(proj_c)
    
    proj_sv = proj_c @ s_vecs
    print("--- final ")
    # print (proj_c, proj_sv)
    print(sv)
    print( np.round(proj_sv - sv))
