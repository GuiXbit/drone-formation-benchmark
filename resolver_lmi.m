function info=resolver_lmi(restricoes,cfg)
sol=optimize(restricoes,[],sdpsettings('solver',cfg.lmi.solver,'verbose',cfg.lmi.verbose));
assert(sol.problem==0,'LMI: %s',sol.info);
residuos=check(restricoes);
assert(all(isfinite(residuos)) && min(residuos)>=-cfg.lmi.feasibility_tolerance,'LMI residuals did not pass validation.');
info=struct('solver',cfg.lmi.solver,'message',sol.info,'min_residual',min(residuos));
end
