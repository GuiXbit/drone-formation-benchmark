function projeto=zhang(p,cfg)
assert(exist('sdpvar','file')~=0,'Add YALMIP to the MATLAB path.');
[A,B]=modelo_continuo(p);
assert(max(abs(imag(p.modes)))<1e-9,'This Zhang implementation requires real graph eigenvalues.');
n=size(A,1); m=size(B,2); q=size(p.EGk,1); e=cfg.lmi.margin;
P=sdpvar(n,n,'symmetric'); Y=sdpvar(m,n,'full');
LMIs=[P>=e*eye(n)];
for lam=real(p.modes).'
    Ac=A*P+P*A'+lam*B*Y+lam*Y'*B'+p.H*p.H';
    M=[Ac lam*Y'*p.EGk';lam*p.EGk*Y -eye(q)];
    LMIs=[LMIs,M<=-e*eye(size(M,1))];
end
LMIs=[LMIs,trace(P)<=cfg.zhang.trace_bound];
info=resolver_lmi(LMIs,cfg);
projeto=struct('K',-value(Y)/value(P),'P',value(P),'solver_info',info,'coupling_gain',1);
end
