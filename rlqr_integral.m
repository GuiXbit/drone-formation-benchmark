function design = rlqr_integral(p,mu,alfa)
n = size(p.F,1);
q = size(p.Ef,1);
lambda = (1+alfa)*mu*norm(p.H'*p.H,2);
assert(mu > 0 && alfa > 0 && lambda > 0);
phi = eye(n)/mu - (p.H*p.H')/lambda;
Sigma = blkdiag(phi,eye(q)/lambda);
B = [p.F; p.Ef];
J = [p.Gk; p.EGk];
T = Sigma + J*(p.R\J');
P = eye(n);
K = zeros(size(p.Gk,2),n);
tol = 1e-12;
for it = 1:20000
    M = T;
    M(1:n,1:n) = M(1:n,1:n) + (P\eye(n));
    Y = M\B;
    Pn = p.Q+B'*Y;
    Pn = (Pn+Pn')/2;
    Kn = p.R\(J'*Y);
    erro = max(norm(Pn-P,'fro')/max(1,norm(P,'fro')),norm(Kn-K,'fro')/max(1,norm(K,'fro')));
    P = Pn;
    K = Kn;
    if erro <= tol
        break;
    end
end
assert(erro <= tol && min(eig(P)) > 0,'Integral synthesis did not converge to a positive definite solution.');
design = struct('K',K,'P',P,'Ki',K(:,end-2:end),'mu',mu,'alfa',alfa,'lambda',lambda,'iterations',it,'residual',erro,'formulation','rlqr_finite_regularization');
end
