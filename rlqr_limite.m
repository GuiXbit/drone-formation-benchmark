function projeto=rlqr_limite(p,cfg)
n=size(p.F,1); m=size(p.Gk,2); q=size(p.Ef,1);
assert(rank(p.EGk)==q,'EG deve ter posto linha pleno.');
P=eye(n); K=zeros(m,n);
historico=zeros(cfg.rlqr.max_iterations,2);
for it=1:cfg.rlqr.max_iterations
    S=p.R+p.Gk'*P*p.Gk;
    sol=[S p.EGk';p.EGk zeros(q)]\[p.Gk'*P*p.F;p.Ef];
    Kn=sol(1:m,:);
    L=p.F-p.Gk*Kn;
    Pn=p.Q+Kn'*p.R*Kn+L'*P*L;
    Pn=(Pn+Pn')/2;
    historico(it,:)=[norm(Pn-P,'fro')/max(1,norm(P,'fro')),norm(Kn-K,'fro')/max(1,norm(K,'fro'))];
    P=Pn; K=Kn;
    if it>=cfg.rlqr.min_iterations && max(historico(it,:))<=cfg.rlqr.tolerance
        break;
    end
end
assert(max(historico(it,:))<=cfg.rlqr.tolerance,'RLQR nao convergiu.');
assert(max(abs(eig(p.F-p.Gk*K)))<1,'Solucao limite nao estabilizante.');
assert(norm(p.Ef-p.EGk*K,'fro')<1e-10,'Cancelamento incorreto.');
projeto=struct('K',K,'P',P,'iterations',it,'convergence',historico(1:it,:),'formulation','original_limit','coupling_gain',1);
end
