function export_formation_illustration(dataFile, outputFolder)
arguments
    dataFile (1,1) string = string(fullfile(fileparts(mfilename('fullpath')),'results','simulation.mat'))
    outputFolder (1,1) string = string(fileparts(dataFile))
end

data = load(dataFile,'results');
comparison = data.results.comparison;
scenario = "Vertical uncertainty";
if isfield(data.results,'scenarioSet') && data.results.scenarioSet == "noise"
    scenario = "Time-varying parametric uncertainty and additive acceleration noise";
elseif any(cellfun(@(run) run.scenario == "Combined uncertainty and disturbance",comparison(:,1)))
    scenario = "Combined uncertainty and disturbance";
end
matches = cellfun(@(run) run.scenario == scenario && run.method == "MAS-RLQR + I",comparison);
assert(nnz(matches) == 1,'Expected one uncertain MAS-RLQR integral run.');
run = comparison{matches};
assert(size(run.pos,2) == 5 && size(run.pos,3) == numel(run.time) && all(isfinite(run.pos),'all'));
assert(run.formationRms(end) <= 0.05,'The final formation is outside the convergence tolerance.');

background = [1 1 1];
foreground = [0.14 0.17 0.21];
colors = [0.02 0.46 0.76; 0.83 0.33 0.04; 0.08 0.57 0.34; 0.76 0.15 0.37; 0.44 0.29 0.74];
formationColor = [0.31 0.36 0.42];
fig = figure('Visible','off','Color',background,'Position',[80 80 1600 1060]);
ax = axes(fig,'Position',[0.15 0.23 0.70 0.67],'Color',background,'XColor',foreground,'YColor',foreground,'ZColor',foreground,'GridColor',foreground,'GridAlpha',0.18,'FontName','Arial','FontSize',31,'LineWidth',1.4,'SortMethod','depth');
hold(ax,'on');
grid(ax,'on');
axis(ax,'vis3d');
horizontalLimit = max(5.2,ceil(max(abs(run.pos(1:2,:,:)),[],'all')+0.5));
xlim(ax,[-horizontalLimit horizontalLimit]);
ylim(ax,[-horizontalLimit horizontalLimit]);
zlim(ax,[0 max(3.2,ceil(max(run.pos(3,:,:),[],'all')+0.5))]);
daspect(ax,[1 1 1]);
view(ax,[-39 30]);
xlabel(ax,'X (m)','Color',foreground,'FontSize',31);
ylabel(ax,'Y (m)','Color',foreground,'FontSize',31);
zlabel(ax,'Altitude (m)','Color',foreground,'FontSize',31);

finalFormation = run.pos(:,[1:end 1],end);
plot3(ax,finalFormation(1,:),finalFormation(2,:),finalFormation(3,:),':','Color',formationColor,'LineWidth',3.8);
model = quadrotor_outline();
for agent = 1:size(run.pos,2)
    path = reshape(run.pos(:,agent,:),3,[]);
    start = path(:,1);
    finish = path(:,end);
    color = colors(agent,:);
    dashedPath = dashed_trajectory(path);
    plot3(ax,dashedPath(1,:),dashedPath(2,:),dashedPath(3,:),'-','Color',color,'LineWidth',5.1);
    plot3(ax,start(1),start(2),start(3),'o','Color',background,'MarkerFaceColor',color,'MarkerSize',14,'LineWidth',1.4);
    plot3(ax,finish(1)+model(1,:),finish(2)+model(2,:),finish(3)+zeros(1,size(model,2)),'Color',color,'LineWidth',5.1);
    plot3(ax,finish(1),finish(2),finish(3),'.','Color',color,'MarkerSize',19);
    text(ax,finish(1),finish(2),finish(3)+0.44,string(agent),'Color',color,'FontName','Arial','FontSize',28,'FontWeight','bold','HorizontalAlignment','center');
end

keyStart = plot3(ax,NaN,NaN,NaN,'o','MarkerFaceColor',foreground,'MarkerEdgeColor',foreground,'MarkerSize',10);
keyPath = plot3(ax,NaN,NaN,NaN,'--','Color',foreground,'LineWidth',5.1);
keyTarget = plot3(ax,NaN,NaN,NaN,':','Color',formationColor,'LineWidth',3.8);
key = legend(ax,[keyStart keyPath keyTarget],{'Initial position','Flight path','Final formation'},'Orientation','horizontal','TextColor',foreground,'Color',background,'Box','off','FontSize',28);
key.Units = 'normalized';
key.Position(1:2) = [(1-key.Position(3))/2 0.035];

if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
drawnow;
exportgraphics(fig,fullfile(outputFolder,'mas_rlqr_formation_trajectories.pdf'),'ContentType','vector','BackgroundColor',background);
exportgraphics(fig,fullfile(outputFolder,'mas_rlqr_formation_trajectories.png'),'Resolution',300,'BackgroundColor',background);
close(fig);
end

function dashedPath = dashed_trajectory(path)
arc = [0 cumsum(vecnorm(diff(path,1,2),2,1))];
[arc,indices] = unique(arc,'stable');
path = path(:,indices);
if numel(arc) < 2
    dashedPath = path;
    return;
end
dashLength = 0.20;
gapLength = 0.10;
segments = cell(1,numel(0:dashLength+gapLength:arc(end)));
for start = 0:dashLength+gapLength:arc(end)
    finish = min(start+dashLength,arc(end));
    distances = [start arc(arc>start & arc<finish) finish];
    samples = interp1(arc,path.',distances,'linear').';
    index = round(start/(dashLength+gapLength))+1;
    segments{index} = [samples nan(3,1)];
end
dashedPath = [segments{:}];
end

function model = quadrotor_outline()
theta = linspace(0,2*pi,21);
arms = 0.22*[1 -1 -1 1; 1 1 -1 -1];
separator = [NaN;NaN];
model = [arms(:,1) arms(:,3) separator arms(:,2) arms(:,4) separator];
for rotor = 1:4
    ring = arms(:,rotor) + 0.13*[cos(theta);sin(theta)];
    model = [model ring separator];
end
end
