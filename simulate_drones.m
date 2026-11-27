function results = simulate_drones(outputFolder, visibility)
% Executa o mesmo ensaio para os cinco métodos e exporta os resultados.
arguments
    outputFolder (1,1) string = string(fullfile(fileparts(mfilename('fullpath')),'results'))
    visibility (1,1) string {mustBeMember(visibility, ["on","off"])} = "off"
end

%% 1. Parâmetros do ensaio e geometria da formação
Ts = 0.05;
time = 0:Ts:36;
N = 5;
controlLimit = 2;
altitude = 2;
uncertaintyAmplitude = 0.30;
angle = pi/2 + (0:N-1)*2*pi/N;
targetRadius = 3.10;
target = [targetRadius*cos(angle); targetRadius*sin(angle); altitude*ones(1,N)];
initialAngle = angle + [-0.30 0.27 -0.20 0.28 -0.33];
initialRadius = [6.7 5.5 7.2 6.3 5.9];
initialPosition = [initialRadius.*cos(initialAngle); initialRadius.*sin(initialAngle); 3.65 0.55 2.95 0.65 2.20];
initialPosition(1:2,:) = initialPosition(1:2,:) - mean(initialPosition(1:2,:),2);

%% 2. Grafo em anel e modos de desacordo
% Gamma é a Laplaciana normalizada pelo grau. O autovalor zero é o modo comum.
adj = circshift(eye(N),1,2) + circshift(eye(N),-1,2);
lap = diag(sum(adj,2)) - adj;
Gamma = diag(sum(adj,2))\lap;
modes = eig(Gamma);
modes = modes(modes > 1e-10);
c = 2/(min(modes) + max(modes));

%% 3. Modelo aumentado e síntese dos controladores
[p,pa] = build_models(Ts,uncertaintyAmplitude);
design = rlqr_integral(pa,2000,1);
design.coupling_gain = c;
K = design.K;

[nominalRadius,endpointRadii] = check_disagreement_modes(pa,modes,c,K);
%% 4. Condições iniciais, incerteza e ruído compartilhado
% Cada coluna de X0 corresponde a um drone: erro de posição e velocidade.
X0 = [initialPosition-target; zeros(3,N)];
delta = sin(2*pi*0.37*time(1:end-1));
scenario = "Time-varying parametric uncertainty and additive acceleration noise";
[accelerationNoise,disturbance] = make_shared_disturbance(N,numel(time)-1);

%% 5. Síntese dos comparadores e simulação
comparatorDesigns = design_lmi_comparators(pa,modes,Ts);
trindadeDesign = design_trindade(pa,modes);
designs = [{design} comparatorDesigns {trindadeDesign}];
methods = ["MAS-RLQR + I","Xu","Zhang","Capone","Trindade et al. (2020)"];

% Cada lei atua sobre as diferenças de estado, posição integral incluída.
comparison = cell(1,numel(methods));
metrics = table();
for m = 1:numel(methods)
    gain = designs{m}.coupling_gain*designs{m}.K;
    controller = @(X,Z) -gain*[X; Z]*Gamma.';
    r = run_scenario(p,time,X0,target,adj,controlLimit,delta,disturbance,controller);
    r.method = methods(m);
    r.scenario = scenario;
    r.summary = addvars(r.summary,r.scenario,r.method,'Before',1,'NewVariableNames',{'Scenario','Method'});
    comparison{m} = r;
    metrics = [metrics; r.summary];
end

%% 6. Dados salvos, figuras e animações
% O primeiro caso é o MAS-RLQR integral; comparison guarda os cinco métodos.
results = comparison{1};
results.design = design;
results.plant = p;
results.augmentedPlant = pa;
results.Gamma = Gamma;
results.edgeCount = nnz(triu(adj,1));
results.nominalModalRadius = nominalRadius;
results.constantEndpointRadii = endpointRadii;
results.comparison = comparison;
results.scenarioSet = "noise";
results.comparatorDesigns = comparatorDesigns;
results.trindadeDesign = trindadeDesign;
results.metrics = metrics;
results.uncertaintyAmplitude = uncertaintyAmplitude;
results.synthesisUncertaintyAmplitude = uncertaintyAmplitude;
results.accelerationNoise = accelerationNoise;
results.noiseSeed = 42;
results.noiseStd_m_s2 = 0.10;
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
dataFile = fullfile(outputFolder,'simulation.mat');
save(dataFile,'results');
disp(metrics);
export_paper_figures(results,outputFolder);
export_formation_illustration(dataFile,outputFolder);
export_formation_gifs(results,outputFolder,visibility);
end

function [p,pa] = build_models(Ts,uncertaintyAmplitude)
I = eye(3);
% Planta da simulação: posição e velocidade, discretizadas com entrada constante.
p.F = [I Ts*I; zeros(3) I];
p.Gk = [Ts^2*I/2; Ts*I];
p.EGk = [0 0 1];
p.Ef = [0 0 1.1 0 0 1.9];
% H seleciona o canal vertical; delta(k) é o multiplicador escalar variável.
p.H = uncertaintyAmplitude*p.Gk(:,3);
% Na síntese, o estado aumentado inclui a integral do desvio da posição-alvo.
Cp = [I zeros(3)];
pa.F = [p.F zeros(6,3); Ts*Cp I];
pa.Gk = [p.Gk; zeros(3)];
pa.H = [p.H; zeros(3,1)];
pa.Ef = [p.Ef zeros(1,3)];
pa.EGk = p.EGk;
% Pesos comuns: posição, velocidade, integral e esforço do atuador.
pa.Q = blkdiag(200*I,5*I,0.15*I);
pa.R = 0.4*I;
end

function [nominalRadius,endpointRadii] = check_disagreement_modes(pa,modes,c,K)
% Conceitos distintos: polos nominais e polos com a incerteza congelada em ±1.
% Esses testes não demonstram estabilidade sob saturação ou variação temporal arbitrária.
nominalRadius = 0;
endpointRadii = zeros(1,2);
for lambda = modes.'
    coupling = c*lambda;
    closedLoop = pa.F-coupling*pa.Gk*K;
    effect = pa.H*(pa.Ef-coupling*pa.EGk*K);
    nominalRadius = max(nominalRadius,max(abs(eig(closedLoop))));
    endpointRadii(1) = max(endpointRadii(1),max(abs(eig(closedLoop-effect))));
    endpointRadii(2) = max(endpointRadii(2),max(abs(eig(closedLoop+effect))));
end
assert(nominalRadius < 1,'Nominal disagreement modes must be stable.');
assert(all(endpointRadii < 1),'Disagreement modes must be stable at both constant endpoints.');
assert(rank(K(:,7:9)) == 3,'The integral gain must act on all three axes.');
end

function [accelerationNoise,disturbance] = make_shared_disturbance(N,sampleCount)
% Uma única realização, com uma linha por drone, é reutilizada por todos os métodos.
previousRng = rng;
rng(42,'twister');
accelerationNoise = 0.10*randn(N,sampleCount);
rng(previousRng);
disturbance = zeros(3,N,sampleCount);
disturbance(3,:,:) = reshape(accelerationNoise,1,N,[]);
end

function results = run_scenario(p,time,X0,target,adj,controlLimit,delta,disturbance,controller)
%% Preparação dos vetores de tempo e de estado
N = size(X0,2);
Ts = time(2)-time(1);
positionIntegral = zeros(3,N);
state = zeros(6,N,numel(time));
state(:,:,1) = X0;
integralState = zeros(3,N,numel(time));
requested = zeros(3,N,numel(time)-1);
applied = requested;
%% Evolução da planta amostra a amostra
for k = 1:numel(time)-1
    X = state(:,:,k);
    % Calcula o comando bruto e limita a norma da aceleração de cada drone.
    requested(:,:,k) = controller(X,positionIntegral);
    applied(:,:,k) = requested(:,:,k)./max(1,vecnorm(requested(:,:,k),2,1)/controlLimit);
    input = applied(:,:,k);
    % O ruído é somado após a saturação. A incerteza multiplica o comando aplicado.
    noiseIndex = min(k,size(disturbance,3));
    state(:,:,k+1) = p.F*X + p.Gk*(input+disturbance(:,:,noiseIndex)) + p.H*delta(k)*(p.Ef*X+p.EGk*input);
    % Euler explícito: usa o erro de posição da amostra atual.
    positionIntegral = positionIntegral + Ts*X(1:3,:);
    integralState(:,:,k+1) = positionIntegral;
    if any(state(3,:,k+1)+target(3,:) <= 0)
        break;
    end
end
%% Recorte do histórico se algum drone atingir o solo
time = time(1:k+1);
state = state(:,:,1:k+1);
integralState = integralState(:,:,1:k+1);
requested = requested(:,:,1:k);
applied = applied(:,:,1:k);
delta = delta(1:k);
if size(disturbance,3)>1
    disturbance = disturbance(:,:,1:k);
end
pos = state(1:3,:,:) + target;
groundContact = any(pos(3,:,end) <= 0);
outcome = "Completed";
if groundContact
    outcome = "Ground contact";
end
%% Erro de formação e separação mínima
% A norma empilha os erros de todas as arestas; o RMS divide por sqrt(nº de arestas).
[i,j] = find(triu(adj,1));
edges = state(1:3,i,:) - state(1:3,j,:);
edgeErrors = reshape(edges,3*numel(i),[]);
interAgentError = vecnorm(edgeErrors,2,1);
formationRms = interAgentError/sqrt(numel(i));
minimumDistance = inf(size(time));
pairs = nchoosek(1:N,2);
for k = 1:size(pairs,1)
    difference = pos(:,pairs(k,1),:) - pos(:,pairs(k,2),:);
    minimumDistance = min(minimumDistance,reshape(vecnorm(difference,2,1),1,[]));
end
%% Critério de acomodação e métricas da simulação
% Exige erro RMS de no máximo 5 cm até o fim da execução completa.
settlingIndex = find(cummax(formationRms(end:-1:1)) <= 0.05,1,'last');
settlingTime = NaN;
if ~groundContact && ~isempty(settlingIndex)
    settlingTime = time(end-settlingIndex+1);
end

assert(all(isfinite(state),'all'));
assert(max(vecnorm(applied,2,1),[],'all') <= controlLimit+1e-12);
% O esforço conta apenas o comando aplicado, sem incluir a aceleração externa.
effort = (time(2)-time(1))*sum(applied.^2,'all');
ise = trapz(time,formationRms.^2);
peak = max(vecnorm(applied,2,1),[],'all');
saturated = sum(vecnorm(requested,2,1)>controlLimit,'all');
summary = table();
summary.InitialError_m = formationRms(1);
summary.FinalError_m = formationRms(end);
summary.SettlingTime5cm_s = settlingTime;
summary.IntegratedSquaredError_m2s = ise;
summary.ControlEffort_m2_s3 = effort;
summary.PeakControl_m_s2 = peak;
summary.MinimumSeparation_m = min(minimumDistance);
summary.SaturatedCommands = saturated;
summary.Outcome = outcome;
summary.EndTime_s = time(end);
summary.MinimumAltitude_m = min(pos(3,:,:),[],'all');
% O RMS temporal dos últimos 5 s usa a norma empilhada, não o RMS por aresta.
if ~groundContact && time(end)>=5
    tail = time>=time(end)-5;
    summary.TailErrorRms5s_m = sqrt(trapz(time(tail),interAgentError(tail).^2)/5);
else
    summary.TailErrorRms5s_m = NaN;
end
results = struct('time',time,'pos',pos,'target',target,'state',state,'integralState',integralState,'requested',requested,'applied',applied,'formationRms',formationRms,'interAgentError',interAgentError,'minimumDistance',minimumDistance,'summary',summary,'delta',delta,'disturbance',disturbance);
end
