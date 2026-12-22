function plot_transition_limits(root,out)
if ~isfolder(out),mkdir(out);end
s=readtable(fullfile(root,'transition','transition.csv'),'TextType','string');
s=sortrows(s(s.mesh==80 & s.fraction>=.20-1e-9 & s.fraction<=.40+1e-9,:),'fraction');
r=readtable(fullfile(root,'joint','joint_intervals.csv'),'TextType','string');
r=r(r.intervals==1536,:);
assert(height(s)==21 && max(abs(s.fraction-(.2:.01:.4)'))<1e-9);
assert(height(r)==8 && all(r.H_updated_MN>r.H_frozen_MN));
x=s.fraction;
local=s.p_local_pct-s.m_local_pct;
path=s.p_integral_pct-s.m_integral_pct;
lo=s.p_minus_m_min_pp;
hi=s.p_minus_m_max_pp;
assert(all(isfinite([local path lo hi]),'all') && all(hi>=lo));
href=mean(s.H_MN./x);
assert(max(abs(s.H_MN-x*href))<1e-8);
font='Times New Roman';ink=[37 49 58]/255;
blue=[0 114 178]/255;rose=[177 79 135]/255;
purple=[112 67 153]/255;rule=[116 131 144]/255;
soils=[213 94 0;0 134 100]/255;
f=figure('Visible','off','Units','centimeters','Position',[1 1 17.6 7.1],...
    'Renderer','painters','Color','w','PaperUnits','centimeters',...
    'PaperPosition',[0 0 17.6 7.1],'PaperSize',[17.6 7.1],...
    'NumberTitle','off','PaperPositionMode','manual');
restore=onCleanup(@()close(f));
f.Units='points';w=f.Position(3);h=f.Position(4);
for k=1:2
    if k==1,pos=[38 33 w/2-48 h-54];else,pos=[w/2+58 33 w/2-66 h-54];end
    a=axes('Parent',f,'Units','points','Position',pos,'PositionConstraint','innerposition',...
        'FontName',font,'FontSize',8.5,'LineWidth',.65,'TickDir','out','Color','w',...
        'XColor',ink,'YColor',ink,'Box','off','TickLength',[2.2/pos(3) .02]);
    hold(a,'on');
    if k==1
        assert(all(abs([local;path;lo;hi])<30));
        a.XLim=[.195 .405];a.XTick=.20:.04:.40;
        a.YLim=[-30 30];a.YTick=-30:10:30;
        xtickformat(a,'%.2f');
        band=patch(a,[x;flipud(x)],[lo;flipud(hi)],[206 218 227]/255,'EdgeColor','none');
        plot(a,a.XLim,[0 0],'-','LineWidth',.65,'Color',rule);
        plot(a,[.28 .28],a.YLim,':','LineWidth',.8,'Color',rule);
        hl=plot(a,x,local,'-o','MarkerIndices',1:2:21,'LineWidth',1.15,...
            'Color',blue,'MarkerFaceColor','w','MarkerSize',3.9);
        hp=plot(a,x,path,'--^','MarkerIndices',1:2:21,'LineWidth',1.15,...
            'Color',rose,'MarkerFaceColor','w','MarkerSize',4.1);
        ylabel(a,'Share difference, {\it p} - {\it m} (pp)','FontName',font,'FontSize',9.15,'Color',ink);
        xlabel(a,'Load fraction {\it H}/{\it H}_{ref}','FontName',font,'FontSize',9.15,'Color',ink);
        keys=[hl hp band];names={'Local','Integrated','24 orders'};
    else
        a.XLim=[9.53 12.84];a.XTick=9.6:.6:12.6;
        a.YLim=[.45 4.55];a.YTick=1:4;
        a.YTickLabel={'150 mm, exact','150 mm, thin','91 mm, exact','91 mm, thin'};
        xtickformat(a,'%.1f');
        for load=href*(9:11)/20
            plot(a,[load load],a.YLim,':','Color',rule,'LineWidth',.85);
        end
        probe=plot(a,[10.3 10.3],a.YLim,'-','Color',purple,'LineWidth',1.05);
        plot(a,a.XLim,[2.5 2.5],'-','Color',[211 220 226]/255,'LineWidth',.5);
        profiles=["Clay_D2","Sand_D2t_Dr55"];
        markers={'s','d'};lines={'--','-.'};segments=gobjects(1,2);
        for j=1:2
            t=r(r.profile==profiles(j),:);
            assert(height(t)==4);
            for i=1:4
                y=1+2*(t.wall_mm(i)==91)+(t.section(i)=="thin_wall")+.18*(3-2*j);
                xs=[t.H_frozen_MN(i) t.H_updated_MN(i)];
                segments(j)=plot(a,xs,[y y],'LineStyle',lines{j},'Color',soils(j,:),...
                    'LineWidth',1.15,'Marker',markers{j},'MarkerSize',4.35,'MarkerFaceColor','w');
                plot(a,xs(2),y,'LineStyle','none','Marker',markers{j},'MarkerSize',4.35,...
                    'MarkerEdgeColor',soils(j,:),'MarkerFaceColor',soils(j,:),'LineWidth',1.15);
            end
        end
        xlabel(a,'Horizontal force, {\it H} (MN)','FontName',font,'FontSize',9.15,'Color',ink);
        keys=[segments probe];names={'Clay D2','Sand 55%','10.3 MN'};
    end
    text(a,0,1+2.5/pos(4),['(' char(96+k) ')'],'Units','normalized','FontName',font,...
        'FontSize',10.5,'FontWeight','bold','Color',ink,'Clipping','off',...
        'VerticalAlignment','bottom','HorizontalAlignment','left','Tag','PanelLabel');
    lg=legend(a,keys,names,'Box','off','Color','none','TextColor',ink,'FontName',font,...
        'FontSize',8.45,'NumColumns',3,'AutoUpdate','off','Interpreter','tex');
    lg.ItemTokenSize=[16 10.6];lg.Units='points';
    if isprop(lg,'Direction'),lg.Direction='normal';end
    drawnow
    dim=lg.Position(3:4);
    lg.Position=[pos(1)+.5*(pos(3)+14-dim(1)) pos(2)+pos(4)+9-dim(2)/2 dim];
    a.Position=pos;a.Units='normalized';lg.Units='normalized';
end
annotation(f,'rectangle',[.001 .001 .998 .998],'Color','w','LineWidth',.1,'Tag','PublicationCanvasBoundary');
drawnow
file=fullfile(out,'Figure_22');
savefig(f,[file '.fig']);
exportgraphics(f,[file '.pdf'],'ContentType','vector','BackgroundColor','white');
print(f,[file '.emf'],'-dmeta','-painters');
print(f,[file '.svg'],'-dsvg','-painters');
end
