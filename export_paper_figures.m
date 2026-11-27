function export_paper_figures(results, outputFolder)
arguments
    results (1,1) struct
    outputFolder (1,1) string = string(fullfile(fileparts(mfilename('fullpath')),'results'))
end

labels = ["Time (s)","Cumulative control effort (m²/s³)","Applied fleet control 2-norm (m/s²)","Inter-agent RMS formation error (m)","5 cm RMS threshold","Fleet upper bound"];
methodColors = [0.04 0.34 0.66; 0.76 0.27 0.08; 0.10 0.51 0.31; 0.64 0.24 0.49; 0.02 0.48 0.55];
styles = ["-","--","-.",":","-."];

if isfield(results,'comparison')
    comparison = results.comparison;
    methods = cellfun(@(run) run.method,comparison(1,:),'UniformOutput',false);
    methods = string(methods);
    included = ismember(methods,["MAS-RLQR + I","Xu","Zhang","Capone","Trindade et al. (2020)"]);
    comparison = comparison(:,included);
    methods = benchmark_method_labels(methods(included));
    scenarioNames = string(cellfun(@(run) run.scenario,comparison(:,1),'UniformOutput',false));
    scenarioFolders = replace(lower(scenarioNames)," ","_");
else
    comparison = results.comparacao(:,[1 end]);
    methods = ["MAS-RLQR + I","Trindade et al. (2020)"];
    scenarioFolders = ["nominal","vertical_uncertainty","constant_disturbance"];
end
for scenario = 1:numel(scenarioFolders)
    folder = outputFolder;
    if numel(scenarioFolders)>1
        folder = fullfile(outputFolder,scenarioFolders(scenario));
    end
    if ~isfolder(folder)
        mkdir(folder);
    end
    [effortFigure,effortAxes] = standard_figure(labels(1),labels(2));
    [errorFigure,errorAxes] = standard_figure(labels(1),labels(4));
    [controlFigure,controlAxes] = standard_figure(labels(1),labels(3));
    errorAxes.YScale = 'linear';
    errorLines = gobjects(1,numel(methods));
    maximumError = 0;
    endTime = 0;
    for method = 1:numel(methods)
        run = comparison{scenario,method};
        if isfield(run,'time')
            time = run.time;
            applied = run.applied;
            rmsError = run.formationRms;
        else
            time = run.tempo;
            applied = run.aplicado;
            rmsError = run.rmsFormacao;
        end
        maximumError = max(maximumError,max(rmsError));
        endTime = max(endTime,time(end));
        methodLabel = methods(method);
        if isfield(run,'summary') && ismember('Outcome',run.summary.Properties.VariableNames) && run.summary.Outcome == "Ground contact"
            methodLabel = methodLabel+" (ground contact)";
        end
        Ts = time(2)-time(1);
        fleetControl = vecnorm(reshape(applied,[],size(applied,3)),2,1);
        effort = [0 cumsum(Ts*fleetControl.^2)];
        plot(effortAxes,time,effort,'Color',methodColors(method,:),'LineStyle',styles(method),'LineWidth',5.1,'DisplayName',methodLabel);
        errorLines(method) = plot(errorAxes,time,rmsError,'Color',methodColors(method,:),'LineStyle',styles(method),'LineWidth',5.1,'DisplayName',methodLabel);
        stairs(controlAxes,time,[fleetControl fleetControl(end)],'Color',methodColors(method,:),'LineStyle',styles(method),'LineWidth',5.1,'DisplayName',methodLabel);
    end
    fleetLimit = 2*sqrt(size(applied,2));
    displayEnd = min(25,endTime);
    xlim(controlAxes,[0 displayEnd]);
    ylim(controlAxes,[0 1.12*fleetLimit]);
    yline(controlAxes,fleetLimit,':',labels(6),'LabelHorizontalAlignment','right','HandleVisibility','off','FontSize',24,'LineWidth',2.7);
    errorAxes.YLim = [0 max(0.055,1.07*maximumError)];
    yline(errorAxes,0.05,':',labels(5),'LabelHorizontalAlignment','right','HandleVisibility','off','FontSize',24,'LineWidth',2.7);
    xlim(effortAxes,[0 displayEnd]);
    xlim(errorAxes,[0 displayEnd]);
    for ax = [effortAxes controlAxes errorAxes]
        legend(ax,'Location','northoutside','Orientation','horizontal','NumColumns',min(3,numel(methods)),'Box','off','FontSize',28);
    end
    add_tail_inset(errorFigure,errorAxes,errorLines,endTime);
    export_figure(effortFigure,folder,'cumulative_control_effort');
    export_figure(controlFigure,folder,'control_action');
    export_figure(errorFigure,folder,'inter_agent_error');
end
end

function add_tail_inset(fig,mainAxes,errorLines,endTime)
tailStart = max(0,endTime-5);
drawnow;
mainPosition = mainAxes.Position;
position = [mainPosition(1)+0.48*mainPosition(3), mainPosition(2)+0.30*mainPosition(4), 0.47*mainPosition(3), 0.49*mainPosition(4)];
inset = axes(fig,'Position',position,'Color','w');
configure_axes(inset);
inset.FontSize = 20;
for line = errorLines
    tail = line.XData >= tailStart & line.XData <= endTime;
    plot(inset,line.XData(tail),100*line.YData(tail),'Color',line.Color,'LineStyle',line.LineStyle,'LineWidth',3.4);
end
xlim(inset,[tailStart endTime]);
ylim(inset,[0 inf]);
inset.YLim = [0 1.08*inset.YLim(2)];
xlabel(inset,'Time (s)','FontSize',22);
ylabel(inset,'RMS error (cm)','FontSize',22);
title(inset,'Final 5 s','FontSize',22,'FontWeight','normal');
end

function [fig,ax] = standard_figure(xLabel,yLabel)
fig = figure('Visible','off','Color','w','Position',[80 80 1600 920]);
ax = axes(fig);
configure_axes(ax);
xlabel(ax,xLabel,'FontSize',31);
ylabel(ax,yLabel,'FontSize',31);
end

function configure_axes(ax)
hold(ax,'on');
grid(ax,'on');
box(ax,'on');
ax.FontName = 'Arial';
ax.FontSize = 31;
ax.LineWidth = 1.4;
ax.GridAlpha = 0.17;
end

function export_figure(fig,folder,name)
exportgraphics(fig,fullfile(folder,name+".pdf"),'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,fullfile(folder,name+".png"),'Resolution',300,'BackgroundColor','white');
close(fig);
end
