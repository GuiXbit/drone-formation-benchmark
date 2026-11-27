function projeto=capone(p,cfg)
assert(exist('sdpvar','file')~=0,'Add YALMIP to the MATLAB path.');
[A,B]=modelo_continuo(p);
assert(max(abs(imag(p.modes)))<1e-9,'This Capone implementation requires real graph eigenvalues.');
n=size(A,1); m=size(B,2); q=size(p.EGk,1); e=cfg.lmi.margin;
eta=sdpvar(1); P=sdpvar(n,n,'symmetric'); Y=sdpvar(m,n,'full'); C=cfg.capone.output_scale*eye(n);
LMIs=[eta>=e,P>=e*eye(n)];
for lam=real(p.modes).'
    Ac=A*P+P*A'+lam*B*Y+lam*Y'*B'+cfg.capone.uncertainty_weight*eta*p.H*p.H';
    M=[Ac lam*Y'*p.EGk' P*C';lam*p.EGk*Y -eta*eye(q) zeros(q,n);C*P zeros(n,q) -eye(n)];
    LMIs=[LMIs,M<=-e*eye(size(M,1))];
end
info=resolver_lmi(LMIs,cfg);
projeto=struct('K',-value(Y)/value(P),'P',value(P),'eta',value(eta),'solver_info',info,'coupling_gain',1);
end
