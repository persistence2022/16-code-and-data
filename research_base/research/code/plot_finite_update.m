function plot_finite_update(folder,out)
if ~isfolder(out),mkdir(out);end
q=readtable(fullfile(folder,'finite_update.csv'),'TextType','string');
ids=["Clay_D2","Sand_D2t_Dr55"];
f=figure('Visible','off','Units','centimeters','Position',[1 1 18 11.7],'Color','w','Renderer','painters');
restore=onCleanup(@()close(f));
set(f,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman',...
    'defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesLineWidth',.7,...
    'defaultLineLineWidth',1.25,'defaultAxesTickDir','out','defaultAxesBox','off',...
    'defaultLegendBox','off','defaultLegendFontSize',8.5);
tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
for k=1:4
 a=nexttile;
 s=sortrows(q(q.case_id==ids(mod(k-1,2)+1),:),'load_fraction');
 assert(height(s)==3 && all(s.subintervals>=16 & s.relative_closure<=1e-3 & s.relative_refinement<=1e-3 & s.relative_step_change<=5e-4 & s.nominal_in_domain & s.path_in_domain & s.soil_first_in_domain));
 assert(max(abs(s.load_fraction-[.1;.5;1]))<1e-12)
 if k<=2
  v=[s.reduction_updated_pct,s.reduction_frozen_pct];
  assert(max(abs(100*(1-v(:,2)./v(:,1))-s.missed_pct))<1e-8)
  bar(a,1:3,v,.88,'grouped','EdgeColor',[.15 .2 .23]);
  ylabel(a,'Displacement reduction (%)')
 else
  v=100*[s.p_m s.m_m s.HB_m s.MB_m]./s.integrated_gap_m;
  assert(all(v(:)>0) && max(abs(sum(v,2)-100))<1e-8)
  bar(a,1:3,v,.59,'stacked','EdgeColor',[.15 .2 .23]);
  ylabel(a,'Share of integrated gap (%)')
 end
 a.XLim=[.45 3.55];a.XTick=1:3;a.XTickLabel={'0.1','0.5','1.0'};
 xlabel(a,'Load fraction {\it H}/{\it H}_{ref}');
 text(a,0,1,['(' char(96+k) ')'],'Units','normalized','FontWeight','bold','Tag','PanelLabel');
end
publication_figure(f,37);
file=fullfile(out,'Figure_19');
savefig(f,[file '.fig']);
exportgraphics(f,[file '.pdf'],'ContentType','vector','BackgroundColor','white');
print(f,[file '.emf'],'-dmeta');
print(f,[file '.svg'],'-dsvg','-painters');
end
