function export_formation_gifs(results,outputFolder,visibility)
arguments
    results (1,1) struct
    outputFolder (1,1) string
    visibility (1,1) string = "off"
end
methods = ["MAS-RLQR + I","Xu","Zhang","Capone","Trindade et al. (2020)"];
files = ["integral_formation","xu_formation","zhang_formation","capone_formation","trindade_formation"];
adj = results.Gamma < 0;
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
for n = 1:numel(results.comparison)
    run = results.comparison{n};
    file = files(methods == run.method);
    run.method = benchmark_method_labels(run.method);
    animate_formation(run,adj,outputFolder,visibility,file);
end
end

function animate_formation(r,adj,outputFolder,visibility,name)
%% Aparência da cena e objetos que serão atualizados
background = [0.045 0.075 0.13];
foreground = [0.86 0.92 0.99];
colors = [0.33 0.82 1; 1 0.65 0.29; 0.36 0.93 0.64; 0.99 0.44 0.64; 0.69 0.59 1];
f = figure('Name',"Drone formation | "+r.method,'Color',background,'Position',[80 80 900 640],'Visible',visibility);
ax = axes(f,'Position',[0.12 0.30 0.76 0.53],'Color',background,'XColor',foreground,'YColor',foreground,'ZColor',foreground,'GridAlpha',0.21,'FontSize',10);
hold(ax,'on');
grid(ax,'on');
axis(ax,'vis3d');
horizontalLimit = max(5.2,ceil(max(abs(r.pos(1:2,:,:)),[],'all')+0.5));
xlim(ax,[-horizontalLimit horizontalLimit]);
ylim(ax,[-horizontalLimit horizontalLimit]);
zlim(ax,[0 max(3.2,ceil(max(r.pos(3,:,:),[],'all')+0.5))]);
daspect(ax,[1 1 1]);
view(ax,[-39 30]);
xlabel(ax,'X (m)','Color',foreground);
ylabel(ax,'Y (m)','Color',foreground);
zlabel(ax,'Altitude (m)','Color',foreground);
annotation(f,'textbox',[0.07 0.933 0.87 0.05],'String',"Five-drone formation  |  "+r.method,'Color',foreground,'FontSize',20,'FontWeight','bold','EdgeColor','none');
annotation(f,'textbox',[0.07 0.89 0.88 0.042],'String','Dotted line: target formation','Color',foreground,'FontSize',11,'EdgeColor','none');
status = annotation(f,'textbox',[0.07 0.011 0.88 0.043],'Color',foreground,'FontSize',11,'EdgeColor','none');
target = r.target(:,[1:end 1]);
plot3(ax,target(1,:),target(2,:),target(3,:),':','Color',foreground,'LineWidth',1.6,'Marker','o','MarkerSize',5);
[i,j] = find(triu(adj,1));
for e = 1:numel(i)
    link(e) = plot3(ax,NaN,NaN,NaN,'-','Color',[0.36 0.49 0.63],'LineWidth',1);
end
theta = linspace(0,2*pi,21);
arms = 0.22*[1 -1 -1 1; 1 1 -1 -1];
model = [arms(:,1) arms(:,3) [NaN;NaN] arms(:,2) arms(:,4) [NaN;NaN]];
for rotor = 1:4
    model = [model arms(:,rotor)+0.13*[cos(theta);sin(theta)] [NaN;NaN]];
end
for n = 1:size(r.pos,2)
    trail(n) = plot3(ax,NaN,NaN,NaN,'Color',colors(n,:)*0.7,'LineWidth',1.35);
    drone(n) = plot3(ax,NaN,NaN,NaN,'Color',colors(n,:),'LineWidth',2.1);
    center(n) = plot3(ax,NaN,NaN,NaN,'o','Color',colors(n,:),'MarkerFaceColor',colors(n,:),'MarkerSize',6);
    number(n) = text(ax,0,0,0,string(n),'Color',colors(n,:),'FontSize',11,'FontWeight','bold','HorizontalAlignment','center');
end
errorAxes = axes(f,'Position',[0.105 0.093 0.79 0.12],'Color',background,'XColor',foreground,'YColor',foreground,'GridAlpha',0.21,'FontSize',9);
hold(errorAxes,'on');
grid(errorAxes,'on');
plot(errorAxes,r.time,r.formationRms,'Color',[0.29 0.45 0.61],'LineWidth',1.1);
curve = plot(errorAxes,NaN,NaN,'Color',colors(1,:),'LineWidth',2);
xlim(errorAxes,[0 r.time(end)]);
ylim(errorAxes,[0 1.1*max(r.formationRms)]);
ylabel(errorAxes,'RMS error (m)');

%% Atualização da cena e gravação dos quadros do GIF
gif = fullfile(outputFolder,name+".gif");
frameStep = 5;
frameDelay = 0.10;
frames = unique([1:frameStep:numel(r.time) numel(r.time)]);
for k = frames
    P = r.pos(:,:,k);
    for e = 1:numel(i)
        points = P(:,[i(e) j(e)]);
        set(link(e),'XData',points(1,:),'YData',points(2,:),'ZData',points(3,:));
    end
    for n = 1:size(P,2)
        trajectory = reshape(r.pos(:,n,1:k),3,[]);
        set(trail(n),'XData',trajectory(1,:),'YData',trajectory(2,:),'ZData',trajectory(3,:));
        set(drone(n),'XData',P(1,n)+model(1,:),'YData',P(2,n)+model(2,:),'ZData',P(3,n)+zeros(1,size(model,2)));
        set(center(n),'XData',P(1,n),'YData',P(2,n),'ZData',P(3,n));
        set(number(n),'Position',P(:,n).'+[0 0 0.28]);
    end
    set(curve,'XData',r.time(1:k),'YData',r.formationRms(1:k));
    status.String = sprintf('Time %.2f s     |     Formation error %.3f m     |     Current minimum distance %.2f m',r.time(k),r.formationRms(k),r.minimumDistance(k));
    drawnow;
    frame = getframe(f);
    [image,colorMap] = rgb2ind(frame.cdata,256);
    if k == 1
        imwrite(image,colorMap,gif,'gif','LoopCount',Inf,'DelayTime',1);
    elseif k == numel(r.time)
        imwrite(image,colorMap,gif,'gif','WriteMode','append','DelayTime',1.5);
        imwrite(frame.cdata,fullfile(outputFolder,name+"_final.png"));
    else
        imwrite(image,colorMap,gif,'gif','WriteMode','append','DelayTime',frameDelay);
    end
end
if visibility == "off"
    close(f);
end
end
