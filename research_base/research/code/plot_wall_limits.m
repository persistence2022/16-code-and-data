function plot_wall_limits(root,out)
if ~isfolder(out),mkdir(out);end
t=readtable(fullfile(root,'design','wall_switches.csv'),'TextType','string');
r=readtable(fullfile(root,'design','wall_limits.csv'),'TextType','string');
t=t(t.intervals==1536,:);
r=r(r.intervals==1536 & r.wall_mm==138 & abs(r.Ds_m-9.625)<1e-8,:);
assert(height(t)==8 && height(r)==4);
assert(all(abs(t.v_mm-70)<1e-5 & abs(t.abs_theta_deg-.25)<1e-6));
assert(all(t.peak_stress_MPa<345) && all(r.stress_MPa<345));
assert(all(abs(r.Hjoint_MN-min(r.Hv_MN,r.Hrot_MN))<1e-7));
font='Times New Roman';ink=[37 49 58]/255;
purple=[112 67 153]/255;rule=[211 220 226]/255;
soils=[213 94 0;0 134 100]/255;
profiles=["Clay_D2","Sand_D2t_Dr55"];
sections=["thin_wall","exact_annulus"];
markers={'s','d'};lines={'--','-.'};
f=figure('Visible','off','Units','centimeters','Position',[1 1 17.6 7.1],...
    'Renderer','painters','Color','w','PaperUnits','centimeters',...
    'PaperPosition',[0 0 17.6 7.1],'PaperSize',[17.6 7.1],...
    'NumberTitle','off','PaperPositionMode','manual');
restore=onCleanup(@()close(f));
f.Units='points';w=f.Position(3);h=f.Position(4);
for k=1:2
    if k==1,pos=[56 33 w/2-65 h-54];else,pos=[w/2+64 33 w/2-74 h-54];end
    a=axes('Parent',f,'Units','points','Position',pos,'PositionConstraint','innerposition',...
        'FontName',font,'FontSize',8.5,'LineWidth',.65,'TickDir','out','Color','w',...
        'XColor',ink,'YColor',ink,'Box','off','TickLength',[2.2/pos(3) .02]);
    hold(a,'on');
    a.YLim=[.45 4.55];
    if k==1
        a.XLim=[130 148];a.XTick=130:3:148;
        a.YTick=[1.5 3.5];a.YTickLabel={'Exact annulus','Thin wall'};
        xlabel(a,'Wall thickness, {\it t} (mm)','FontName',font,'FontSize',9.15,'Color',ink);
        xp=138;probeName='138 mm';
    else
        a.XLim=[12.19 12.46];a.XTick=12.20:.05:12.45;
        a.YTick=1:4;
        a.YTickLabel={'Exact, {\it H}_{\theta}','Exact, {\it H}_{\it v}',...
            'Thin wall, {\it H}_{\theta}','Thin wall, {\it H}_{\it v}'};
        xtickformat(a,'%.2f');
        xlabel(a,'Horizontal force, {\it H} (MN)','FontName',font,'FontSize',9.15,'Color',ink);
        xp=12.3;probeName='12.3 MN';
    end
    plot(a,a.XLim,[2.5 2.5],'-','Color',rule,'LineWidth',.5);
    if k==1
        gap=4.1*4.5/pos(4);
        yline=[a.YLim(1) 3.9-gap NaN 3.9+gap a.YLim(2)];
    else
        yline=a.YLim;
    end
    probe=plot(a,xp*ones(size(yline)),yline,'-','Color',purple,'LineWidth',1.05);
    segments=gobjects(1,2);
    for j=1:2
        for i=1:2
            y0=5.5-2*i;
            if k==1
                pair=sortrows(t(t.profile==profiles(j) & t.section==sections(i),:),'Ds_m');
                assert(height(pair)==2 && max(abs(pair.Ds_m-[8.75;9.625]))<1e-8);
                xs=pair.wall_mm';
                assert(all(xs>a.XLim(1) & xs<a.XLim(2)) && xs(1)<xs(2));
                y=y0+.40*(3-2*j);
                segments(j)=plot(a,xs,[y y],'LineStyle',lines{j},'Color',soils(j,:),...
                    'LineWidth',1.15,'Marker',markers{j},'MarkerSize',4.35,'MarkerFaceColor','w');
                plot(a,xs(2),y,'LineStyle','none','Marker',markers{j},'MarkerSize',4.35,...
                    'MarkerEdgeColor',soils(j,:),'MarkerFaceColor',soils(j,:),'LineWidth',1.15);
                if j==1 && i==1
                    text(a,xs(2)+.65,y,sprintf('%.2f',xs(2)),'FontName',font,...
                        'FontSize',8.5,'HorizontalAlignment','left','Color',ink);
                elseif j==2 && i==2
                    text(a,xs(1)-.65,y,sprintf('%.2f',xs(1)),'FontName',font,...
                        'FontSize',8.5,'HorizontalAlignment','right','Color',ink);
                end
            else
                row=r(r.profile==profiles(j) & r.section==sections(i),:);
                assert(height(row)==1);
                xs=[row.Hv_MN row.Hrot_MN];
                assert(all(xs>a.XLim(1) & xs<a.XLim(2)));
                for b=1:2
                    y=y0+.5*(3-2*b)+.18*(3-2*j);
                    segments(j)=plot(a,[xp xs(b)],[y y],'LineStyle',lines{j},...
                        'Color',soils(j,:),'LineWidth',1.15,'Marker',markers{j},...
                        'MarkerSize',4.35,'MarkerFaceColor',soils(j,:),'MarkerIndices',2);
                end
            end
        end
    end
    text(a,0,1+2.5/pos(4),['(' char(96+k) ')'],'Units','normalized','FontName',font,...
        'FontSize',10.5,'FontWeight','bold','Color',ink,'Clipping','off',...
        'VerticalAlignment','bottom','HorizontalAlignment','left','Tag','PanelLabel');
    lg=legend(a,[segments probe],{'Clay D2','Sand 55%',probeName},'Box','off',...
        'Color','none','TextColor',ink,'FontName',font,'FontSize',8.45,...
        'NumColumns',3,'AutoUpdate','off','Interpreter','tex');
    lg.ItemTokenSize=[16 10.6];lg.Units='points';
    if isprop(lg,'Direction'),lg.Direction='normal';end
    drawnow
    dim=lg.Position(3:4);
    lg.Position=[pos(1)+.5*(pos(3)+14+7*(k==2)-dim(1)) pos(2)+pos(4)+9-dim(2)/2 dim];
    a.Position=pos;a.Units='normalized';lg.Units='normalized';
end
annotation(f,'rectangle',[.001 .001 .998 .998],'Color','w','LineWidth',.1,'Tag','PublicationCanvasBoundary');
drawnow
file=fullfile(out,'Figure_23');
savefig(f,[file '.fig']);
exportgraphics(f,[file '.pdf'],'ContentType','vector','BackgroundColor','white');
print(f,[file '.emf'],'-dmeta','-painters');
print(f,[file '.svg'],'-dsvg','-painters');
end
