function [metrics, synthesis] = summarize_benchmark(dataFile, reportFile, repeats)
% Lê uma simulação salva, calcula métricas comuns e mede a síntese offline.
arguments
    dataFile (1,1) string = string(fullfile(fileparts(mfilename('fullpath')),'results','simulation.mat'))
    reportFile (1,1) string = string(fullfile(fileparts(dataFile),'benchmark_summary.md'))
    repeats (1,1) double {mustBeInteger,mustBePositive} = 7
end

%% 1. Ler a simulação e ordenar os métodos
data = load(dataFile,'results');
results = data.results;
comparison = results.comparison;
methods = string(cellfun(@(run) run.method,comparison(1,:),'UniformOutput',false));
benchmarkMethods = ["MAS-RLQR + I","Xu","Zhang","Capone","Trindade et al. (2020)"];
[available,columns] = ismember(benchmarkMethods,methods);
assert(all(available),'The full five-controller benchmark is required.');
comparison = comparison(:,columns);
methods = benchmarkMethods;
%% 2. Avaliar os dados salvos com os mesmos pesos para todos
metrics = evaluate_runs(results,comparison);

%% 3. Medir a síntese separadamente da simulação
synthesis = measure_synthesis(results,comparison{1,1},methods,repeats);

%% 4. Exibir as tabelas e exportar o resumo
disp(metrics);
disp(synthesis);
write_report(reportFile,metrics,synthesis,repeats,results.augmentedPlant);
end

function metrics = evaluate_runs(results,comparison)
% Conta cada aresta não dirigida uma única vez.
linked = results.Gamma < 0;
[i,j] = find(triu(linked | linked.',1));
stateWeights = diag(results.augmentedPlant.Q);
inputWeight = results.augmentedPlant.R;
metrics = table();
for s = 1:size(comparison,1)
    for m = 1:size(comparison,2)
        run = comparison{s,m};
        Ts = run.time(2)-run.time(1);
        % O custo de estado inclui posição, velocidade e integral nas arestas.
        state = [run.state; run.integralState];
        difference = state(:,i,:) - state(:,j,:);
        weightedEdgeCost = reshape(sum(stateWeights.*difference.^2,[1 2]),1,[]);
        % Integração trapezoidal do estado; comando constante em cada amostra.
        % Somente a aceleração aplicada entra no custo de controle.
        U = reshape(run.applied,3,[]);
        inputCost = Ts*sum(U.*(inputWeight*U),'all');
        cost = trapz(run.time,weightedEdgeCost)+inputCost;
        % Pico da frota: norma dos comandos dos drones empilhados no mesmo instante.
        peakFleet = max(vecnorm(reshape(run.applied,[],size(run.applied,3)),2,1));
        peakRequested = max(vecnorm(reshape(run.requested,[],size(run.requested,3)),2,1));
        peakError = max(run.interAgentError);
        finalError = run.interAgentError(end);
        effort = run.summary.ControlEffort_m2_s3;
        row = table();
        row.Scenario = run.scenario;
        row.Method = benchmark_method_labels(run.method);
        row.FinalCost = cost;
        row.ControlEffort = effort;
        row.PeakFleetApplied = peakFleet;
        row.PeakFleetRequested = peakRequested;
        row.PeakDroneApplied = run.summary.PeakControl_m_s2;
        row.PeakError = peakError;
        row.FinalError = finalError;
        row.SettlingTime_s = run.summary.SettlingTime5cm_s;
        row.SaturatedCommands = run.summary.SaturatedCommands;
        row.MinimumSeparation_m = run.summary.MinimumSeparation_m;
        row.EndTime_s = run.summary.EndTime_s;
        row.Outcome = run.summary.Outcome;
        % Reusa a métrica salva; só calcula quando ela não existe nos dados.
        if ismember('TailErrorRms5s_m',run.summary.Properties.VariableNames)
            row.TailErrorRms5s_m = run.summary.TailErrorRms5s_m;
        elseif row.Outcome ~= "Ground contact" && run.time(end)>=5
            tail = run.time>=run.time(end)-5;
            row.TailErrorRms5s_m = sqrt(trapz(run.time(tail),run.interAgentError(tail).^2)/5);
        else
            row.TailErrorRms5s_m = NaN;
        end
        metrics = [metrics; row];
    end
end
end

function synthesis = measure_synthesis(results,firstRun,methods,repeats)
modes = eig(results.Gamma);
modes = modes(modes>1e-10);
Ts = firstRun.time(2)-firstRun.time(1);
plant = results.augmentedPlant;
timings = nan(repeats,numel(methods));
% A rodada zero aquece MATLAB e os solvers e não entra na tabela.
for trial = 0:repeats
    start = tic;
    gain = rlqr_integral(plant,results.design.mu,results.design.alfa);
    elapsed = toc(start);
    % Recomeça o estado interno do YALMIP antes de montar as LMIs.
    yalmip('clear');
    otherGains = design_lmi_comparators(plant,modes,Ts);
    trindade = design_trindade(plant,modes);
    assert(norm(gain.K-results.design.K,'fro') < 1e-9);
    if trial > 0
        timings(trial,:) = [elapsed cellfun(@(design) design.synthesisSeconds,otherGains) trindade.synthesisSeconds];
    end
end
counts = sum(isfinite(timings),1).';
synthesis = table(benchmark_method_labels(methods(:)),counts,median(timings,1).',min(timings,[],1).',max(timings,[],1).','VariableNames',{'Method','Trials','Median_s','Min_s','Max_s'});
end

function write_report(reportFile,metrics,synthesis,repeats,plant)
% Mantém o relatório em inglês; esta função só formata os dados das tabelas.
file = fopen(reportFile,'w','n','UTF-8');
assert(file~=-1,'Cannot open the report file.');
cleanup = onCleanup(@() fclose(file));
fprintf(file,'# Five-controller benchmark summary\n\n');
fprintf(file,'Five drones, spread initial layout, 0.05 s sample period, 36 s horizon, and a 2 m/s² applied acceleration limit per drone.\n\n');
fprintf(file,'Common weights: Q = diag(%g I, %g I, %g I), R = %g I.\n\n',plant.Q(1,1),plant.Q(4,4),plant.Q(7,7),plant.R(1,1));
fprintf(file,'The final cost integrates the weighted squared position, velocity and integral edge errors plus the weighted squared applied accelerations. Each undirected edge is counted once. State terms use trapezoidal quadrature and applied commands use zero-order hold.\n\n');
fprintf(file,'MAS-RLQR and Xu use Q and R directly in their synthesis. Zhang and Capone retain their original LMI constraints and select a scalar gain multiplier using the nominal modal quadratic cost with the common weights. Trindade preserves the relative weights of its published feedback terms and uses the same scalar tuning criterion.\n\n');
fprintf(file,'Peak fleet control is the largest 2-norm of the stacked applied accelerations. Peak drone control is the largest applied 2-norm of any individual drone. Peak requested is the fleet 2-norm before clipping. The error is the 2-norm of the stacked relative position errors. Settling requires the error to stay at or below 0.05√5 m, equivalent to 5 cm RMS, through the end of the full run.\n\n');
fprintf(file,'A dash in the settling column means the criterion was not met. The dagger marks a run stopped at ground contact. Its final error and accumulated quantities are reported at the stop time and cover a shorter interval.\n\n');
fprintf(file,'The final-five-second RMS is the square root of the trapezoidal time average of the squared inter-agent error norm over the last five seconds. It is unavailable for interrupted runs. Control effort and the input term in the cost use the saturated command before external noise is added.\n\n');
%% Tabelas de desempenho por cenário
scenarios = unique(metrics.Scenario,'stable');
for s = 1:numel(scenarios)
    fprintf(file,'## %s\n\n',scenarios(s));
    rows = metrics(metrics.Scenario==scenarios(s),:);
    fprintf(file,'| Method | Final cost | Effort (m²/s³) | Peak applied fleet (m/s²) | Peak requested fleet (m/s²) | Peak applied drone (m/s²) | Peak error (m) | Final error (m) | Final 5 s RMS (m) | Settling (s) | Saturated commands | Min. separation (m) | End (s) |\n');
    fprintf(file,'|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n');
    for m = 1:height(rows)
        row = rows(m,:);
        method = row.Method;
        if row.Outcome == "Ground contact"
            method = method+" †";
        end
        settling = "—";
        if isfinite(row.SettlingTime_s)
            settling = sprintf('%.2f',row.SettlingTime_s);
        end
        tailRms = "Unavailable";
        if isfinite(row.TailErrorRms5s_m)
            tailRms = sprintf('%.5g',row.TailErrorRms5s_m);
        end
        fprintf(file,'| %s | %.6g | %.4f | %.4f | %.4f | %.4f | %.5g | %.5g | %s | %s | %d | %.4f | %.2f |\n',method,row.FinalCost,row.ControlEffort,row.PeakFleetApplied,row.PeakFleetRequested,row.PeakDroneApplied,row.PeakError,row.FinalError,tailRms,settling,row.SaturatedCommands,row.MinimumSeparation_m,row.EndTime_s);
    end
    fprintf(file,'\n');
end
%% Tabela dos tempos de síntese
fprintf(file,'## Synthesis wall time\n\n');
fprintf(file,'One warm-up per method, then %d measured runs in MATLAB %s on %s. Timings cover Riccati synthesis, LMI construction and solve, or scalar tuning as applicable. They exclude simulation, figure export, graph preprocessing and post-synthesis modal checks. The timing repetitions use the same design settings as the benchmark. The scenario metrics use the saved simulation gains. The Trindade time covers the scalar retuning performed in this benchmark.\n\n',repeats,version('-release'),computer);
fprintf(file,'| Method | Runs | Median (ms) | Min. (ms) | Max. (ms) |\n|---|---:|---:|---:|---:|\n');
for m = 1:height(synthesis)
    row = synthesis(m,:);
    if row.Trials==0
        fprintf(file,'| %s | — | Not reported | — | — |\n',row.Method);
    else
        fprintf(file,'| %s | %d | %.3f | %.3f | %.3f |\n',row.Method,row.Trials,1000*row.Median_s,1000*row.Min_s,1000*row.Max_s);
    end
end
end
