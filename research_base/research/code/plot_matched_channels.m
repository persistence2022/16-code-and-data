function plot_matched_channels(folder,out)
if ~isfolder(out),mkdir(out);end
q=readtable(fullfile(folder,'matched_channels.csv'),'TextType','string');
ids=["Clay_D1","Clay_D2","Sand_D2t_Dr55","Sand_D2t_Dr85"];
f=figure('Visible','off','Units','centimeters','Position',[1 1 18 12.6],'Color','w','Renderer','painters');
restore=onCleanup(@()close(f));
set(f,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman',...
    'defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesLineWidth',.7,...
    'defaultLineLineWidth',1.25,'defaultAxesTickDir','out','defaultAxesBox','off',...
    'defaultLegendBox','off','defaultLegendFontSize',8.5);
tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
for k=1:4
 a=nexttile;
 s=sortrows(q(q.case_id==ids(k),:),'load_fraction');
 assert(height(s)==3 && max(abs(s.load_fraction-[.1;.5;1]))<1e-12);
 x=[.8 1.2 1.8 2.2 2.8 3.2];v=zeros(6,4);
 v(1:2:end,:)=s{:,{'moment_p_pct','moment_m_pct','moment_HB_pct','moment_MB_pct'}};
 v(2:2:end,:)=s{:,{'sensitivity_p_pct','sensitivity_m_pct','sensitivity_HB_pct','sensitivity_MB_pct'}};
 assert(all(v(:)>0) && max(abs(sum(v,2)-100))<1e-4);
 bar(a,x,v,.9,'stacked','EdgeColor',[.15 .2 .23]);
 for j=1:6
  labels={'Balance','Slope'};
  text(a,x(j),102.8,labels{1+mod(j-1,2)},'FontSize',8.25,'Color',[37 49 58]/255,'FontName','Times New Roman','VerticalAlignment','bottom','HorizontalAlignment','center');
 end
 a.XLim=[.48 3.52];a.XTick=1:3;a.XTickLabel={'0.1','0.5','1.0'};
 xlabel(a,'Load fraction {\it H}/{\it H}_{ref}');
 ylabel(a,'Channel share (%)')
 text(a,0,1,['(' char(96+k) ')'],'Units','normalized','FontWeight','bold','Tag','PanelLabel');
end
publication_figure(f,38);
file=fullfile(out,'Figure_S19');
savefig(f,[file '.fig']);
exportgraphics(f,[file '.pdf'],'ContentType','vector','BackgroundColor','white');
print(f,[file '.emf'],'-dmeta');
print(f,[file '.svg'],'-dsvg','-painters');
end
