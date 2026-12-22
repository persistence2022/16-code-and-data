function plot_additional_checks
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'code'),fullfile(root,'pisa_model'));out=figure_output();
[~,mi]=resolve_current_run(fullfile(root,'current_mechanism.json'),root);[~,di]=resolve_current_run(fullfile(root,'current_design_formal.json'),root);[~,fi]=resolve_current_run(fullfile(root,'field_validation','current_formal.json'),root);[~,bi]=resolve_current_run(fullfile(root,'design_baselines','current_formal.json'),root);
A=readtable(fullfile(mi.run,'adjoint_derivatives.csv'));B=readtable(fullfile(root,'pisa_model','results','independent_bvp_matlab_comparison.csv'));F=readtable(fullfile(fi.run,'numerical_checks','mesh_convergence.csv'));
C=readtable(fullfile(bi.run,'predicted_curves.csv'));E=readtable(fullfile(bi.run,'curve_metrics.csv'));PC=readtable(fullfile(di.run,'predicted_curves.csv'));PE=readtable(fullfile(di.run,'curve_metrics.csv'));
T=readtable(fullfile(root,'sources','design_benchmarks','published_design_curves.csv'));cases=["Clay_D1","Clay_D2","Sand_D2t_Dr55","Sand_D2t_Dr85"];
blue=[0 114 178]/255;orange=[213 94 0]/255;green=[0 158 115]/255;purple=[204 121 167]/255;colors=[blue;orange;green;purple];
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesLineWidth',.7,'defaultLineLineWidth',1.25,'defaultAxesTickDir','out','defaultLegendBox','off','defaultLegendFontSize',8);
f=canvas(2,2,18,13);
for j=1:4,nexttile;hold on;q=A(string(A.case_id)==cases(j)&A.relative_step==1e-4,:);v=[q.p_derivative,q.m_derivative,q.HB_derivative,q.MB_derivative];v=v./q.soil_derivative;bb=bar(q.load_fraction,v,'stacked');for k=1:4,bb(k).FaceColor=colors(k,:);end;xticks([.1 .5 1]);xlabel('Load ratio, {\it H}/{\it H}_{ref}');ylabel('Signed soil-derivative fraction');ylim([0 1.2]);panel(j);if j==1,lg=legend({'{\it p}','{\it m}','{\it H}_{B}','{\it M}_{B}'},'Orientation','horizontal');lg.Layout.Tile='south';end;end
saveall(f,'Fig27_soil_derivative_channels');

f=canvas(2,2,18,13);
for k=1:2
 nexttile(k);hold on;for j=1:2,L=[20 60];q=B(B.L_m==L(j),:);nn=unique(q.elements);val=zeros(size(nn));for ii=1:numel(nn),if k==1,val(ii)=max(q.H_relative_error(q.elements==nn(ii)));else,val(ii)=max(q.theta_relative_error(q.elements==nn(ii)));end;end;loglog(nn,100*val,'-o','Color',colors(j,:),'MarkerSize',4);end;set(gca,'XScale','log','YScale','log');yline(.1,':k');xlabel('Number of embedded elements');if k==1,ylabel('Maximum load error (%)');else,ylabel('Maximum rotation error (%)');end;panel(k);if k==1,lg=legend({'Sand C1','Sand C4','0.1% screening level'},'Orientation','horizontal');lg.Layout.Tile='north';end
end
ids=unique(strcat(string(F.pile_id),"/",string(F.scenario_id)),'stable');
for k=1:2,nexttile(k+2);hold on;for j=1:numel(ids),mask=strcat(string(F.pile_id),"/",string(F.scenario_id))==ids(j);q=F(mask,:);if k==1,v=abs(q.Kinit_rel_to120);else,v=abs(q.H01D_rel_to120);end;plot(q.elements(q.elements<120),100*v(q.elements<120),'-o','Color',colors(j,:),'MarkerSize',4);end;set(gca,'YScale','log');xlabel('Number of embedded elements');if k==1,ylabel('Stiffness change to 120 elements (%)');else,ylabel('Load change to 120 elements (%)');end;panel(k+2);end
lg=legend({'DL1, PISA','DL1, API 36°','CL1, PISA','CL1, Matlock'},'Interpreter','none','Orientation','horizontal','NumColumns',4);lg.Layout.Tile='south';
axs=findall(f,'Type','axes');for ax=axs',yl=ylim(ax);ylim(ax,[yl(1)*.6 yl(2)*4]);if strcmp(ax.XScale,'log'),xlim(ax,[16 235]);xticks(ax,[20 40 80 200]);else,xlim(ax,[35 83]);xticks(ax,[40 80]);end;end
saveall(f,'Fig28_independent_numerical_checks');

f=canvas(2,2,18,13);
for j=1:4
 nexttile;hold on;[x,y]=published_curve(T,cases(j),'3D','ult');plot(x,y/1e6,'k-');
 q=PC(string(PC.case_id)==cases(j)&string(PC.model)=="Full",:);plot(q.head_w_m,q.H_N/1e6,'Color',blue);
 mods=unique(string(C.model(string(C.case_id)==cases(j))),'stable');styles={'--','-.',':'};
 for k=1:3,q=C(string(C.case_id)==cases(j)&string(C.model)==mods(k),:);plot(q.head_w_m,q.H_N/1e6,'Color',orange,'LineStyle',styles{k});end
 [~,g]=design_config(cases(j));xlim([0 g(1)/10]);xlabel('Ground displacement, {\it v}_{G} (m)');ylabel('Lateral load, {\it H} (MN)');panel(j);
 if j==1,legend({'Published 3D','Four reactions','Baseline low','Baseline middle','Baseline high'},'Location','southeast','FontSize',7.5);end
end
saveall(f,'Fig29_large_pile_baseline_curves');

f=canvas(2,2,18,13);
for j=1:4
 nexttile;hold on;plot([-10 10 10 -10 -10],[-10 -10 10 10 -10],':','Color',[.6 .6 .6]);plot(0,0,'k+','MarkerSize',7);
 q=PE(string(PE.case_id)==cases(j)&string(PE.model)=="Full"&string(PE.reference)=="3D",:);
 plot(100*(q.ratio_endpoint(string(q.regime)=="sd")-1),100*(q.ratio_endpoint(string(q.regime)=="ult")-1),'o','Color',blue,'MarkerFaceColor',blue,'MarkerSize',5);
 if j<=2,mods=["Matlock_e004_J050","Matlock_e005_J050","Matlock_e007_J050"];else,mods=["API_phi32","API_phi36","API_phi40"];end
 v=zeros(3,2);
 for k=1:3,q=E(string(E.case_id)==cases(j)&string(E.model)==mods(k),:);v(k,:)=[100*(q.ratio_endpoint(string(q.regime)=="sd")-1),100*(q.ratio_endpoint(string(q.regime)=="ult")-1)];end
 plot(v(:,1),v(:,2),'--','Color',orange,'HandleVisibility','off');
 keyShapes={'v','s','^'};
 for k=1:3,plot(v(k,1),v(k,2),keyShapes{k},'Color',orange,'MarkerSize',5,'MarkerFaceColor','w');end
 xlabel('Small-displacement endpoint error (%)');ylabel('Large-displacement endpoint error (%)');panel(j);if j==1,lg=legend({'10% window','Published 3D','Four reactions','Baseline low','Baseline middle','Baseline high'},'Orientation','horizontal','NumColumns',3);lg.Layout.Tile='south';end
end
saveall(f,'Fig30_baseline_regime_tradeoffs');
 function f=canvas(nr,nc,w,h),f=figure('Visible','off','Units','centimeters','Position',[1 1 w h],'Color','w','Renderer','painters');tiledlayout(nr,nc,'TileSpacing','compact','Padding','compact');end
 function panel(k),title('');text(.015,.985,['(' char('a'+k-1) ')'],'Units','normalized','VerticalAlignment','top','FontSize',10,'FontWeight','bold','Tag','PanelLabel');end
 function saveall(f,id)
  for ax=reshape(findall(f,'Type','axes'),1,[]),ax.FontSize=9;ax.XLabel.FontSize=10;ax.YLabel.FontSize=10;end
  for lg=reshape(findall(f,'Type','legend'),1,[]),lg.FontSize=8.5;end
  for tx=reshape(findall(f,'Tag','PanelLabel'),1,[]),tx.FontSize=10.5;end
  drawnow;for ax=reshape(findall(f,'Type','axes'),1,[]),ax.Box='off';end
  publication_figure(f,id);[~,id]=figure_output(id);
  savefig(f,fullfile(out,[id '.fig']));exportgraphics(f,fullfile(out,[id '.pdf']),'ContentType','vector');print(f,fullfile(out,[id '.svg']),'-dsvg');print(f,fullfile(out,[id '.emf']),'-dmeta');close(f);
 end
end
