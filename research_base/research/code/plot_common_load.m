function plot_common_load(file,out)
if ~isfolder(out),mkdir(out);end
q=readtable(file,'TextType','string');
q=q(q.test=="common" & q.section=="thin_wall" & q.mesh==40,:);
ids=["Clay_D2","Sand_D2t_Dr55"];
assert(height(q)==80);
ink=[37 49 58]/255; palette=[213 94 0;0 134 100]/255;
mk={'s','d'}; ls={'--','-.'}; t=[.091 .15];
f=figure('Visible','off','Units','centimeters','Position',[1 1 18 12.2],...
    'Renderer','painters','Color','w','PaperUnits','centimeters',...
    'PaperPosition',[0 0 18 12.2],'PaperSize',[18 12.2],'NumberTitle','off');
restore=onCleanup(@()close(f));
f.Units='points'; w=f.Position(3)/2;h=f.Position(4)/2;
for k=1:4
    col=mod(k-1,2); row=double(k>2);
    a=axes('Parent',f,'Units','points','Position',[38+col*w,33+(1-row)*h,w-48,h-49],...
        'FontName','Times New Roman','FontSize',8.5,'LineWidth',.65,'TickDir','out',...
        'XColor',ink,'YColor',ink,'Box','off','TickLength',[2.2/(w-48) .02]);
    hold(a,'on');
    for j=1:2
        d=sortrows(q(q.profile==ids(j) & abs(q.t_m-t(col+1))<1e-8,:),'H_MN');
        assert(height(d)==20 && all(diff(d.H_MN)>0));
        if j==1 && k==1,H=d.H_MN;else,assert(max(abs(H-d.H_MN))<1e-9);end
        if k<=2,y=d.rF_pct;else,y=d.e_pct;end
        plot(a,H,y,'LineWidth',1.15,'LineStyle',ls{j},'Color',palette(j,:),...
            'Marker',mk{j},'MarkerSize',3.6,'MarkerFaceColor','w');
    end
    a.XLim=[0 23];a.XTick=0:5:20;
    if k<=2
        a.YLim=[0 10];a.YTick=0:2:10;
        ylab='Force increase, {\it r}_{F} (%)';where='southeast';
    else
        a.YLim=[0 65];a.YTick=0:10:60;
        ylab='Displacement bias, {\it e}_{freeze} (%)';where='northwest';
    end
    xlabel(a,'Horizontal force, {\it H} (MN)','FontSize',9.15,'Color',ink);
    ylabel(a,ylab,'FontSize',9.15,'Color',ink);
    text(a,0,1+1.6/a.Position(4),['(' char(96+k) ')'],'Units','normalized','FontName','Times New Roman',...
        'FontSize',10.5,'FontWeight','bold','VerticalAlignment','bottom','Color',ink,'Tag','PanelLabel');
    lg=legend(a,{'Clay D2','Sand 55%'},'Location',where,'Box','off','FontName','Times New Roman',...
        'FontSize',8.45,'TextColor',ink,'AutoUpdate','off','Color','none');
    lg.ItemTokenSize=[19 10.6];
    a.Units='normalized';
end
annotation(f,'rectangle',[.001 .001 .998 .998],'Color','w','LineWidth',.1,'Tag','PublicationCanvasBoundary');
drawnow;
base=fullfile(out,'Figure_21');
savefig(f,[base '.fig']);
exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
print(f,[base '.emf'],'-dmeta','-painters');
print(f,[base '.svg'],'-dsvg','-painters');
end
