function projeto=xu2016(p,cfg)
assert(exist('sdpvar','file')~=0,'Add YALMIP to the MATLAB path.');
n=size(p.F,1); m=size(p.Gk,2); q=size(p.Ef,1); e=cfg.lmi.margin;
X=sdpvar(n,n,'symmetric'); W=sdpvar(m,n,'full'); eps_lmi=sdpvar(1);
Xi=blkdiag(X,X); Wi=blkdiag(W,W);
Ai=blkdiag(p.F,p.F); Bi=blkdiag(p.Gk,p.Gk); Di=blkdiag(p.H,p.H);
E1i=blkdiag(p.Ef,p.Ef); E2i=blkdiag(p.EGk,p.EGk);
Qi=blkdiag(p.Q,p.Q); Ri=blkdiag(p.R,p.R);
LMIs=[eps_lmi>=e,X>=e*eye(n)];
for lam=p.modes.'
    J=[real(lam) -imag(lam);imag(lam) real(lam)];
    rx=kron(J,eye(n)); ru=kron(J,eye(m)); rq=kron(J,eye(q));
    Qmodo=rx'*Qi*rx;
    M=[eps_lmi*Di*Di'-Xi, Ai*Xi-rx*Bi*Wi, zeros(2*n,2*q), zeros(2*n), zeros(2*n,2*m); (Ai*Xi-rx*Bi*Wi)', -Xi, (E1i*Xi-rq*E2i*Wi)', Xi, Wi'*ru'; zeros(2*q,2*n), E1i*Xi-rq*E2i*Wi, -eps_lmi*eye(2*q), zeros(2*q,2*n), zeros(2*q,2*m); zeros(2*n), Xi, zeros(2*n,2*q), -(Qmodo\eye(2*n)), zeros(2*n,2*m); zeros(2*m,2*n), ru*Wi, zeros(2*m,2*q), zeros(2*m,2*n), -(Ri\eye(2*m))];
    LMIs=[LMIs,(M+M')/2<=-e*eye(size(M,1))];
end
sol=optimize(LMIs,[],sdpsettings('solver',cfg.lmi.solver,'verbose',cfg.lmi.verbose));
assert(sol.problem==0,'Xu: %s',sol.info);
residuos=check(LMIs);
assert(all(isfinite(residuos)) && min(residuos)>=-cfg.lmi.feasibility_tolerance,'Xu LMI residuals did not pass validation.');
info=struct('solver',cfg.lmi.solver,'message',sol.info,'min_residual',min(residuos));
projeto=struct('K',value(W)/value(X),'X',value(X),'solver_info',info,'coupling_gain',1);
end
