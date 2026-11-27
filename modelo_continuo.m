function [A,B]=modelo_continuo(p)
n=size(p.F,1); m=size(p.Gk,2);
sistema=d2c(ss(p.F,p.Gk,eye(n),zeros(n,m),p.Ts),'zoh');
A=sistema.A; B=sistema.B;
assert(isreal(A) && isreal(B),'The ZOH conversion returned complex matrices.');
end
