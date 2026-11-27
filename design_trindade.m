function design = design_trindade(plant,modes)
start = tic;
gain = 2*[1.4*eye(3) 1.4*1.2*eye(3) 1.4*0.15*eye(3)];
[scale,score] = tune_weighted_gain(plant,modes,gain,@(K) true);
design = struct('K',gain,'coupling_gain',scale,'weightedScore',score,'synthesisSeconds',toc(start));
end
