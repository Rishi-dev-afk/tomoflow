import numpy as np, io, contextlib, wallident as wi
for (a,ko,G,ke) in [(0.5,4.,2.,0.001),(0.5,4.,2.,0.0007),(0.5,1.,2.,0.004),(0.5,1.,2.,0.002)]:
    r,H=wi.load(a,ko,G,ke)
    hb,ub,out,g1,P=wi.bulk(a,ko,G,ke,r)
    i,s,dnw,kappa,ts,g=g1["inner"]
    u_,d1,d2=P(-1.0),P.deriv(1)(-1.0)*2,P.deriv(2)(-1.0)*4
    w=d1+u_/a; dw=d2+d1/a-u_/a**2
    g1a=-32/(15*np.pi)*w-ko*kappa*w+ko/4*dw
    ev=np.arange(2,12,2); wk=-(wi.S(1,ev)+wi.S(3,ev))/8
    t=[wk[j]*hb[k][0] for j,k in enumerate(ev)]
    th=ke*ts*g1a/4
    # T1 by k, h3b/8, and the leading analytic pieces
    k2=t[0]; rest=sum(t[1:]); h3=hb[3][0]/8
    print((a,ko,ke),"k2 %.4e  k4 %.3e k6 %.2e  h3b/8 %.4e | k2-h3b/8 %.5e  +rest %.5e | theory[actual] %.5e | k2-h3b/8-theory %.3e, rest %.3e, total diff %.3e"%(k2,t[1],t[2],h3,k2-h3,k2-h3+rest,th,k2-h3-th,rest,k2-h3+rest-th))
