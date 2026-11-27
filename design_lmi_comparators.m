function designs = design_lmi_comparators(plant, modes, sampleTime)
assert(exist('sdpvar','file')~=0 && exist('sedumi','file')~=0,'YALMIP and SeDuMi must be on the MATLAB path.');
plant.modes = modes;
plant.Ts = sampleTime;
cfg.lmi = struct('solver','sedumi','verbose',0,'margin',1e-8,'feasibility_tolerance',1e-6);
cfg.zhang = struct('trace_bound',9);
cfg.capone = struct('output_scale',0.2,'uncertainty_weight',0.19);
methods = {@xu2016,@zhang,@capone};
names = ["Xu","Zhang","Capone"];
designs = cell(1,numel(methods));
for method = 1:numel(methods)
    start = tic;
    design = methods{method}(plant,cfg);
    if method>1
        [A,B] = modelo_continuo(plant);
        [design.coupling_gain,design.weightedScore] = tune_weighted_gain(plant,modes,design.K,@(K) preserves_lmi(plant,cfg,design,K,method,A,B));
    end
    design.synthesisSeconds = toc(start);
    design.Ki = design.K(:,7:9);
    design.integralGainRank = rank(design.Ki);
    assert(design.integralGainRank == 3,'%s: the integral gain does not act on all three axes.',names(method));
    rho = 0;
    for mode = modes.'
        rho = max(rho,max(abs(eig(plant.F-mode*plant.Gk*(design.coupling_gain*design.K)))));
    end
    design.method = names(method);
    design.nominalModalRadius = rho;
    assert(isfinite(rho) && rho < 1,'%s: sampled nominal disagreement radius is %.8f.',names(method),rho);
    designs{method} = design;
end
end

function valid = preserves_lmi(plant,cfg,design,gain,method,A,B)
P = design.P;
Y = -gain*P;
n = size(A,1);
q = size(plant.EGk,1);
valid = true;
for mode = plant.modes.'
    cross = mode*plant.EGk*Y;
    base = A*P+P*A'+mode*(B*Y+Y'*B');
    if method==2
        M = [base+plant.H*plant.H' cross'; cross -eye(q)];
    else
        C = cfg.capone.output_scale*eye(n);
        eta = design.eta;
        M = [base+cfg.capone.uncertainty_weight*eta*(plant.H*plant.H') cross' P*C'; cross -eta*eye(q) zeros(q,n); C*P zeros(n,q) -eye(n)];
    end
    if max(eig((M+M')/2))>cfg.lmi.feasibility_tolerance
        valid = false;
        return;
    end
end
end
