function plot_validation_figures(selected)

if nargin==0,selected=strings(0);else,selected=string(selected);end
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'code'),fullfile(root,'pisa_model'));
out=figure_output();
[~,d]=resolve_current_run(fullfile(root,'current_design_formal.json'),root);[~,m]=resolve_current_run(fullfile(root,'current_mechanism.json'),root);
C=readtable(fullfile(d.run,'predicted_curves.csv'));E=readtable(fullfile(d.run,'curve_metrics.csv'));P=readtable(fullfile(d.run,'matched_load_moments.csv'));
B=readtable(fullfile(d.run,'reaction_balance.csv'));G=readtable(fullfile(m.run,'geometry_counterfactuals.csv'));A=readtable(fullfile(m.run,'adjoint_derivatives.csv'));
Z=readtable(fullfile(m.run,'depth_derivative_contributions.csv'));S=readtable(fullfile(m.run,'soil_sensitivity_curves.csv'));
T=readtable(fullfile(root,'sources','design_benchmarks','published_design_curves.csv'));
cases=["Clay_D1","Clay_D2","Sand_D2t_Dr55","Sand_D2t_Dr85"];
labels={'Clay D1','Clay D2','Sand 55%','Sand 85%'};
blue=[0 114 178]/255;orange=[213 94 0]/255;green=[0 158 115]/255;purple=[204 121 167]/255;gray=[.48 .5 .52];
cols=[blue;orange;green;purple;[.34 .7 .9];[.9 .65 0];[.15 .15 .15]];
styles={'-','--','-.',':'};
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman',...
 'defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesLineWidth',.7,'defaultLineLineWidth',1.25,...
 'defaultAxesTickDir','out','defaultAxesBox','off','defaultLegendBox','off','defaultLegendFontSize',8);

f=canvas(2,2,18,13);
geom=readtable(fullfile(root,'published_data','pisa_2m_geometry.csv'));
nexttile;hold on;scatter([7.5 8.75],[3 4],55,blue,'o','filled');scatter([8.75 8.75],[4 4],92,orange,'s','LineWidth',1.2);
scatter([2 2],[10.35 10.6]/2,45,green,'^','filled');scatter([2 2],[10.61 10.57]/2,45,purple,'d','filled');
xlabel('Diameter, {\it D} (m)');ylabel('Embedment ratio, {\it L/D}');xlim([1 10]);ylim([1.8 5.8]);
legend({'Clay design','Sand design','Cowden pair','Dunkirk pair'},'Location','southwest');panel(1);
nexttile;hold on;scatter([7.5 8.75],[.068 .091],55,blue,'o','filled');scatter(8.75,.15,55,orange,'s','LineWidth',1.2);scatter(2,.025,55,green,'^','filled');scatter(2,.038,55,purple,'d','filled');
xlabel('Diameter, {\it D} (m)');ylabel('Wall thickness, {\it t} (m)');xlim([1 10]);ylim([0 .17]);panel(2);
nexttile;bar([4 4 2],'FaceColor',blue);xticks(1:3);xticklabels({'3D cases','Field piles','Field pairs'});ylabel('Count');ylim([0 5]);panel(3);
nexttile;hold on;plot([5 10 10 5 5],[2 2 6 6 2],':','Color',gray);scatter([7.5 8.75 8.75],[3 4 4],40,blue,'filled');scatter(geom.D_m,geom.L_installed_m./geom.D_m,40,orange,'filled');
xlabel('Diameter, {\it D} (m)');ylabel('{\it L/D}');xlim([1 11]);ylim([1 7]);legend({'Published geometry domain','Design cases','Field transfer'},'Location','southoutside','FontSize',7.5);panel(4);
saveall(f,'Fig04_evidence_coverage');

O=readtable(fullfile(root,'soil_profiles','offshore_profiles_0p05m.csv'));
CF=readtable(fullfile(root,'published_data','cowden_interpreted_soil_profiles.csv'));
DF=readtable(fullfile(root,'published_data','dunkirk_interpreted_G0_profile.csv'));
f=canvas(2,2,18,13);
nexttile;hold on;plot(O.su_kPa,O.z_m,'Color',blue);q=CF(string(CF.variable)=="su_kPa",:);plot(q.value,q.z_m,'o--','Color',green,'MarkerSize',3);set(gca,'YDir','reverse');ylim([-3.6 20]);yticks(0:5:20);xlabel('Undrained strength, {\it s}_{u} (kPa)');ylabel('Depth, {\it z} (m)');legend({'Offshore reference','Cowden interpretation'},'Location','southwest');panel(1);
nexttile;hold on;plot(O.G0_MPa,O.z_m,'Color',blue);q=CF(string(CF.variable)=="G0_MPa",:);plot(q.value,q.z_m,'o--','Color',green,'MarkerSize',3);set(gca,'YDir','reverse');ylim([-3.6 20]);yticks(0:5:20);xlabel('Shear modulus, {\it G}_{0} (MPa)');ylabel('Depth, {\it z} (m)');legend({'Offshore reference','Cowden interpretation'},'Location','southwest');panel(2);
nexttile;hold on;zz=linspace(0,35,201)';for j=1:2,dr=[.55 .85];ss=pisa_dunkirk_soil(zz,dr(j));plot(ss.G0_Pa/1e6,zz,'Color',cols(j+2,:),'LineStyle',styles{j});end;plot(DF.value,DF.z_m,'o--','Color',gray,'MarkerSize',3);set(gca,'YDir','reverse');ylim([-3.6 20]);yticks(0:5:20);xlabel('Shear modulus, {\it G}_{0} (MPa)');ylabel('Depth, {\it z} (m)');legend({'Offshore 55%','Offshore 85%','Dunkirk interpretation'},'Location','southwest');panel(3);
nexttile;hold on;errorbar(O.su_kPa(1:20:401),O.z_m(1:20:401),O.su_graphical_bound_kPa(1:20:401),'horizontal','.','Color',blue,'CapSize',2);set(gca,'YDir','reverse');ylim([-3.6 20]);yticks(0:5:20);xlabel('Offshore {\it s}_{u} (kPa)');ylabel('Depth, {\it z} (m)');legend({'Graphical reading range'},'Location','southwest');panel(4);
saveall(f,'Fig05_soil_inputs');

for group=1:2
 f=canvas(2,2,18,13);ci=(group-1)*2+(1:2);
 for ii=1:2
  c=cases(ci(ii));[~,gg]=design_config(c);
  for k=1:2
   if k==1,rg='ult';scale=1;xl='Ground displacement, {\it v}_{G} (m)';else,rg='sd';scale=1e3;xl='Ground displacement, {\it v}_{G} (mm)';end
   nexttile((k-1)*2+ii);hold on;
   [x,y]=published_curve(T,c,'3D',rg);plot(x*scale,y/1e6,'k-','LineWidth',1.1);
   [x,y]=published_curve(T,c,'published_1D',rg);plot(x*scale,y/1e6,'--','Color',gray);
   q=C(string(C.case_id)==c&string(C.model)=="Full",:);plot(q.head_w_m*scale,q.H_N/1e6,'Color',blue);
   if k==1,xlim([0 gg(1)/10]);else,xlim([0 gg(1)/10000*scale]);end
   xlabel(xl);ylabel('Lateral load, {\it H} (MN)');panel((k-1)*2+ii);
   if ii==1&&k==1,legend({'Published 3D','Published 1D','Four-reaction model'},'Location','southeast');end
  end
 end
 if group==1,id='Fig06_clay_design_curves';
 else,id='Fig07_sand_design_curves';end
 saveall(f,id);
end

for group=1:2
 f=canvas(2,2,18,13);ci=(group-1)*2+(1:2);
 for ii=1:2
  c=cases(ci(ii));
  for k=1:2
   frac=[.5 1];frac=frac(k);nexttile((k-1)*2+ii);hold on;
   [z,M]=published_curve(T,c,'3D','m',frac);plot(M/1e6,z,'k-');
   [z,M]=published_curve(T,c,'published_1D','m',frac);plot(M/1e6,z,'--','Color',gray);
   q=P(string(P.case_id)==c&P.load_fraction==frac,:);plot(abs(q.M_theta_Nm)/1e6,q.z_m,'Color',blue);set(gca,'YDir','reverse');
   xlabel('Bending moment, {\it M} (MN m)');ylabel('Depth, {\it z} (m)');panel((k-1)*2+ii);
   if ii==1&&k==1,legend({'Published 3D','Published 1D','Four-reaction model'},'Location','northwest');end
  end
 end
 if group==1,id='Fig08_clay_moment_profiles';else,id='Fig09_sand_moment_profiles';end
 saveall(f,id);
end

f=canvas(2,2,18,13);ee=E(string(E.reference)=="3D"&string(E.model)=="Full",:);
for k=1:2
 nexttile(k);hold on;rg=["sd","ult"];q=ee(string(ee.regime)==rg(k),:);
 eh=errorbar(1:4,100*q.NMAE,100*(q.NMAE-q.NMAE_graphical_lower),100*(q.NMAE_graphical_upper-q.NMAE),'o','Color',blue,'MarkerFaceColor',blue,'CapSize',5);screen=yline(10,':','Color',gray,'LineWidth',1);xticks(1:4);xticklabels(labels);xlim([.5 4.5]);ylim([-.35 11.5]);ylabel('Curve NMAE (%)');panel(k);
 if k==1,lg=legend([eh screen],{'NMAE and graphical reading bounds','10% screening level'},'Orientation','horizontal');lg.Layout.Tile='north';end
end
nexttile;hold on;for k=1:2,rg=["sd","ult"];q=ee(string(ee.regime)==rg(k),:);plot(1:4,100*(q.ratio_endpoint-1),'-o','Color',cols(k,:),'MarkerSize',4);end;yline(0,':k');xticks(1:4);xticklabels(labels);ylabel('Endpoint load error (%)');legend({'Small displacement','Large displacement'},'Location','southwest');panel(3);
nexttile;me=readtable(fullfile(d.run,'moment_metrics.csv'));vals=zeros(4,2);for j=1:4,vals(j,:)=100*me.moment_NMAE(string(me.case_id)==cases(j))';end;bb=bar(vals);bb(1).FaceColor=orange;bb(2).FaceColor=green;xticks(1:4);xticklabels(labels);ylabel('Moment-profile NMAE (%)');legend({'0.5{\it H}_{ref}','{\it H}_{ref}'},'Location','northeast');panel(4);
saveall(f,'Fig10_prediction_errors');

f=canvas(2,2,18,13);bf=B(string(B.model)=="Full",:);mom=[bf.p_resultant_moment_Nm,bf.distributed_moment_Nm,bf.base_H_moment_Nm,bf.base_M_Nm];mom=mom./sum(mom,2);
reactionTickLabels={'Clay\newlineD1','Clay\newlineD2','Sand\newline55%','Sand\newline85%'};
nexttile;bb=bar(mom,'stacked');for j=1:4,bb(j).FaceColor=cols(j,:);end;xticks(1:4);xticklabels(reactionTickLabels);ylabel({'Signed moment','equilibrium fraction'});legend({'{\it p}','{\it m}','{\it H}_{B}','{\it M}_{B}'},'Location','southoutside','Orientation','horizontal');panel(1);
nexttile;forces=[bf.distributed_H_N bf.base_H_N];forces=forces./sum(forces,2);bb=bar(forces,'stacked');bb(1).FaceColor=blue;bb(2).FaceColor=green;xticks(1:4);xticklabels(reactionTickLabels);ylabel({'Signed force','equilibrium fraction'});legend({'Distributed force','Base shear'},'Location','southoutside','Orientation','horizontal');panel(2);
UP=readtable(fullfile(d.run,'ultimate_profiles.csv'));
for k=1:2,nexttile(k+2);hold on;for j=1:4,q=UP(string(UP.case_id)==cases(j)&string(UP.model)=="Full",:);[~,gg]=design_config(cases(j));if k==1,xx=q.p_N_per_m/1e6;else,xx=q.m_N/1e6;end;plot(xx,q.z_m/gg(3),'Color',cols(j,:),'LineStyle',styles{j});end;set(gca,'YDir','reverse');ylabel('Normalized depth, {\it z/L}');if k==1,xlabel('Distributed force, {\it p} (MN/m)');else,xlabel('Distributed moment, {\it m} (MN)');end;panel(k+2);end
legend(labels,'Location','southoutside','NumColumns',2);
saveall(f,'Fig11_reaction_channels');

mods=["Full","p_only","No_m","No_HB","No_MB"];
f=canvas(2,2,18,13);
for j=1:4,nexttile;hold on;values=zeros(5,2);for k=1:2,rg=["sd","ult"];for im=1:5,q=E(string(E.case_id)==cases(j)&string(E.model)==mods(im)&string(E.reference)=="3D"&string(E.regime)==rg(k),:);values(im,k)=q.ratio_endpoint;end;end;bb=bar(values);bb(1).FaceColor=blue;bb(2).FaceColor=orange;yline(1,':k');xticks(1:5);xticklabels({'Full','Only {\it p}','No {\it m}','No {\it H}_{B}','No {\it M}_{B}'});ylabel('Predicted / 3D endpoint load');panel(j);if j==1,lg=legend({'Small displacement','Large displacement','Reference ratio = 1'},'Orientation','horizontal');lg.Layout.Tile='south';end;end
saveall(f,'Fig12_component_ablation');

f=canvas(2,2,18,13);
for j=1:4,nexttile;hold on;mm=["Full","EB_limit","Exact_annulus"];for k=1:3,q=C(string(C.case_id)==cases(j)&string(C.model)==mm(k),:);plot(q.head_w_m*1e3,q.H_N/1e6,'Color',cols(k,:),'LineStyle',styles{k});end;[~,gg]=design_config(cases(j));xlim([0 gg(1)/10000*1e3]);xlabel('Ground displacement, {\it v}_{G} (mm)');ylabel('Lateral load, {\it H} (MN)');panel(j);if j==1,legend({'Thin wall, Timoshenko','Euler–Bernoulli limit','Exact annulus, Timoshenko'},'Location','southeast');end;end
saveall(f,'Fig13_beam_assumptions');

for view=1:2
 f=canvas(2,2,18,13);
 for j=1:4
  nexttile;hold on;keys=gobjects(1,0);for k=1:3,frac=[.1 .5 1];frac=frac(k);u=G(string(G.case_id)==cases(j)&G.load_fraction==frac&string(G.treatment)=="Updated",:);fr=G(string(G.case_id)==cases(j)&G.load_fraction==frac&string(G.treatment)=="Frozen",:);
   if view==1
    base=u.w_m(u.D_ratio==1);keys(end+1)=plot(u.D_ratio,u.w_m/base,'Color',blue,'LineStyle',styles{k},'Marker','o','MarkerSize',3);keys(end+1)=plot(fr.D_ratio,fr.w_m/base,'Color',orange,'LineStyle',styles{k},'Marker','s','MarkerSize',3);
    if ismember('actual_geometry_domain',u.Properties.VariableNames),bad=~u.actual_geometry_domain|~u.w_within_0p1D;mark=plot(u.D_ratio(bad),u.w_m(bad)/base,'kx','MarkerSize',5,'HandleVisibility','off');bad=~fr.actual_geometry_domain|~fr.w_within_0p1D;plot(fr.D_ratio(bad),fr.w_m(bad)/base,'kx','MarkerSize',5,'HandleVisibility','off');end
   else
    bias=100*(fr.w_m./u.w_m-1);keys(end+1)=plot(u.D_ratio,bias,'Color',cols(k,:),'LineStyle',styles{k},'Marker','o','MarkerSize',3);
    if ismember('actual_geometry_domain',u.Properties.VariableNames),bad=~u.actual_geometry_domain|~u.w_within_0p1D|~fr.w_within_0p1D;mark=plot(u.D_ratio(bad),bias(bad),'kx','MarkerSize',5,'HandleVisibility','off');end
   end
  end
  xlabel('Actual / nominal diameter, {\it D/D}_{0}');if view==1,ylabel('Displacement / nominal value');else,ylabel('Frozen-diameter displacement bias (%)');yline(0,':','Color',gray);end;panel(j);
  if view==1,yl=ylim;ylim([yl(1),yl(2)+.16*diff(yl)]);xlim([.89 1.12]);end
  if j==1
   mark.HandleVisibility='on';
   if view==1
    lg=legend([keys mark],{'Updated, 0.1','Frozen, 0.1','Updated, 0.5','Frozen, 0.5','Updated, 1.0','Frozen, 1.0','Outside calibration'},'NumColumns',4);
   else
    lg=legend([keys mark],{'0.1{\it H}_{ref}','0.5{\it H}_{ref}','{\it H}_{ref}','Outside calibration'},'Orientation','horizontal');
   end
   lg.Layout.Tile='south';lg.ItemTokenSize=[23 14];
  end
 end
 if view==1,id='Fig14_geometry_counterfactuals';
 else,id='Fig15_frozen_diameter_bias';end
 saveall(f,id);
end

f=canvas(2,2,18,13);
for j=1:4,nexttile;hold on;q=A(string(A.case_id)==cases(j)&A.relative_step==1e-4,:);bb=bar(q.load_fraction,-[q.beam_derivative q.soil_derivative],'stacked');bb(1).FaceColor=blue;bb(2).FaceColor=orange;plot(q.load_fraction,-q.central_derivative,'ks','MarkerSize',5,'LineStyle','none');xticks([.1 .5 1]);xlabel('Load ratio, {\it H}/{\it H}_{ref}');ylabel({'Negative displacement','derivative (m/m)'});panel(j);if j==1,legend({'Beam term','Soil term','Central difference'},'Location','northwest');end;end
saveall(f,'Fig16_adjoint_decomposition');

f=canvas(2,4,18,16);zd=table;
for j=1:4
 q=Z(string(Z.case_id)==cases(j)&Z.load_fraction==1,:);[cfg,gg]=design_config(cases(j));aa=pisa_assemble(cfg,gg(1),gg(2),gg(3));dp=q.p_derivative_contribution./aa.weights;dm=q.m_derivative_contribution./aa.weights;
 nexttile(j);hold on;plot(dp,q.z_m/gg(3),'Color',blue);plot(dm,q.z_m/gg(3),'Color',orange);set(gca,'YDir','reverse');ax=gca;ax.XAxis.Exponent=0;xtickformat('%.3f');xlabel({'Local sensitivity','density (m^{-1})'});ylabel('Normalized depth, {\it z/L}');panel(j);
 nexttile(j+4);hold on;plot(cumsum(q.p_derivative_contribution),q.z_m/gg(3),'Color',blue);plot(cumsum(q.m_derivative_contribution),q.z_m/gg(3),'Color',orange);plot(cumsum(q.p_derivative_contribution+q.m_derivative_contribution),q.z_m/gg(3),'--','Color',green);set(gca,'YDir','reverse');xlabel({'Cumulative sensitivity','(m/m)'});ylabel('Normalized depth, {\it z/L}');panel(j+4);
 if j==1,lg=legend({'{\it p} term','{\it m} term','Distributed sum'},'NumColumns',3);lg.Layout.Tile='south';end
 zq=table(repmat(cases(j),height(q),1),q.z_m,dp,dm,cumsum(q.p_derivative_contribution),cumsum(q.m_derivative_contribution),'VariableNames',{'case_id','z_m','p_density_per_m','m_density_per_m','p_cumulative','m_cumulative'});zd=[zd;zq];
end

for ax=reshape(findall(f,'Type','axes'),1,[]),ax.YLim=[-.07 1.02];ax.YTick=0:.2:1;ax.YDir='reverse';end
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.FontSize=10.5;ax.XLabel.FontSize=10.5;ax.YLabel.FontSize=10.5;end
for lg=reshape(findall(f,'Type','legend'),1,[]),lg.FontSize=10;end
saveall(f,'Fig17_depth_resolved_sensitivity');

f=canvas(1,2,18,7.8);
nexttile;hold on;for j=1:4,q=A(string(A.case_id)==cases(j)&A.relative_step==1e-4,:);semilogy(q.load_fraction,max(q.relative_difference,1e-15),'-o','Color',cols(j,:),'MarkerSize',4);end;set(gca,'YScale','log');xlabel('Load ratio, {\it H}/{\it H}_{ref}');ylabel('Relative derivative discrepancy');legend(labels,'Location','northwest','FontSize',7.5);panel(1);
nexttile;hold on;for j=1:4,q=A(string(A.case_id)==cases(j)&A.relative_step==1e-4,:);plot(q.load_fraction,100*(q.incorrect_no_transpose_derivative./q.adjoint_derivative-1),'-o','Color',cols(j,:),'MarkerSize',4);end;yline(0,':','Color',gray);xlabel('Load ratio, {\it H}/{\it H}_{ref}');ylabel('Error without adjoint transpose (%)');panel(2);
saveall(f,'Fig18_adjoint_consistency');

f=canvas(2,2,18,13);scenarios=["Nominal","G0_0p8","G0_1p2","Strength_low","Strength_high"];
for j=1:4,nexttile;hold on;cc=[.15 .15 .15;blue;blue;orange;orange];st={'-','--','-','--','-'};for k=1:5,q=S(string(S.case_id)==cases(j)&string(S.scenario)==scenarios(k),:);plot(q.head_w_m,q.H_N/1e6,'Color',cc(k,:),'LineStyle',st{k});end;xlabel('Ground displacement, {\it v}_{G} (m)');ylabel('Lateral load, {\it H} (MN)');panel(j);if j==1,legend({'Nominal','0.8{\it G}_{0}','1.2{\it G}_{0}','Lower strength','Higher strength'},'Location','southeast','FontSize',7.5);elseif j==3,legend({'Nominal','0.8{\it G}_{0}','1.2{\it G}_{0}','Lower relative density','Higher relative density'},'Location','southeast','FontSize',7.5);end;end
saveall(f,'Fig19_soil_sensitivity');

V=readtable(fullfile(root,'pisa_model','results','published_sand_table7_verification.csv'));
f=canvas(1,2,18,7.8);
for k=1:2,nexttile;hold on;for j=1:2,ids=["C1","C4"];q=V(string(V.case_id)==ids(j),:);[nn,ord]=sort(q.elements);if k==1,vals=abs(q.Hult_MN-q.Hult_published_MN);else,vals=abs(q.Hsd_MN-q.Hsd_published_MN);end;loglog(nn,max(vals(ord),1e-9),'-o','Color',cols(j,:),'MarkerSize',4);end;set(gca,'XScale','log','YScale','log');yline(.00005,':k');xlabel('Number of embedded elements');ylabel('Published-table difference (MN)');panel(k);if k==1,lg=legend({'C1','C4','Half last reported digit'},'Location','southoutside','Orientation','horizontal');lg.Layout.Tile='south';end;end
saveall(f,'Fig20_published_table_reproduction');

 function f=canvas(nr,nc,w,h),f=figure('Visible','off','Units','centimeters','Position',[1 1 w h],'Color','w','Renderer','painters');tiledlayout(nr,nc,'TileSpacing','compact','Padding','compact');end
 function panel(k),title('');text(.015,.985,['(' char('a'+k-1) ')'],'Units','normalized','VerticalAlignment','top','FontSize',10,'FontWeight','bold','Tag','PanelLabel');end
 function saveall(f,id)
  if ~isempty(selected)&&~any(startsWith(string(id),selected)),close(f);return;end
  for ax=reshape(findall(f,'Type','axes'),1,[]),ax.FontSize=9;ax.XLabel.FontSize=10;ax.YLabel.FontSize=10;end
  for lg=reshape(findall(f,'Type','legend'),1,[]),lg.FontSize=8.5;end
  for tx=reshape(findall(f,'Tag','PanelLabel'),1,[]),tx.FontSize=10.5;end
  drawnow;axs=findall(f,'Type','axes');for ax=axs',ax.Title.String='';ax.Box='off';end
  if ismember(id,{'Fig05_soil_inputs','Fig10_prediction_errors'}),f.PaperUnits='centimeters';f.Units='centimeters';fp=f.Position;f.PaperPosition=[0 0 fp(3:4)];f.PaperSize=fp(3:4);f.PaperPositionMode='manual';annotation(f,'rectangle',[0.002 0.002 0.996 0.996],'Color',[1 1 1],'LineWidth',0.1,'Tag','PublicationCanvasBoundary');drawnow;end
  publication_figure(f,id);[~,id]=figure_output(id);
  savefig(f,fullfile(out,[id '.fig']));exportgraphics(f,fullfile(out,[id '.pdf']),'ContentType','vector','BackgroundColor','white');print(f,fullfile(out,[id '.svg']),'-dsvg');print(f,fullfile(out,[id '.emf']),'-dmeta');
  close(f);
 end
end
