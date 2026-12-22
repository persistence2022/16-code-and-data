function out=plot_evaluation_results(sourceDir)

here=fileparts(mfilename('fullpath'));
if nargin<1,sourceDir=fullfile(here,'reference_results');end
out=figure_output();
T=readtable(fullfile(sourceDir,'null_test_prediction_and_interval.csv'));
A=readtable(fullfile(sourceDir,'query_costs.csv'),'TextType','string');
S=readtable(fullfile(sourceDir,'cost_and_quality_summary.csv'),'TextType','string');
E=readtable(fullfile(sourceDir,'paired_adaptive_minus_periodic_cost.csv'));
record=jsondecode(fileread(fullfile(sourceDir,'operator_residuals.json')));n=record.null_control;
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman');

rc=[0 .447 .698;.9 .48 0;0 .62 .45];rm={'o','s','^'};
f=canvas();t=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
a=nexttile(t);hold(a,'on');h=gobjects(3,1);
for j=1:3,r=T.constraint==j;h(j)=plot(a,T.direct_prediction(r),T.source_prediction(r),rm{j},'Color',rc(j,:),'MarkerSize',3,'LineWidth',.65);end
v=[min(T.direct_prediction) max(T.direct_prediction)];eq=plot(a,v,v,'k--','LineWidth',.7);xlabel(a,'Direct reference prediction');ylabel(a,'Source-corrected prediction');
lg=legend(a,[h;eq],{'Rotation','Displacement','Stress','Equality'},'Location','northwest','Box','off','FontSize',8);lg.ItemTokenSize=[18 12];lg.Orientation='horizontal';lg.NumColumns=4;lg.Layout.Tile='north';panel(a,'a');
b=nexttile(t);hold(b,'on');
for j=1:3,r=T.constraint==j;semilogy(b,T.row(r),max(abs(T.source_minus_direct(r)),1e-16),rm{j},'Color',rc(j,:),'MarkerSize',2.6,'LineWidth',.6);end
set(b,'YScale','log');xlabel(b,'Held-out row index');ylabel(b,'Absolute prediction difference');yline(b,1e-10,'k:','Tolerance','LineWidth',.8,'LabelVerticalAlignment','bottom','FontName','Times New Roman','FontSize',8);ylim(b,[1e-16 1e-9]);panel(b,'b');
c=nexttile(t);values=[n.max_operator_additivity_absolute_error,n.max_reference_operator_implementation_error,n.max_saved_source_minus_direct_absolute_error];
plot(c,1:3,max(values,1e-16),'ko','MarkerFaceColor',[.45 .25 .65],'MarkerSize',4);set(c,'YScale','log','XTick',1:3,'XTickLabel',{'Additivity','Direct vs. {\bf\it S}{\bf\it Y}','Saved means'});xlim(c,[.5 3.5]);ylim(c,[1e-16 1e-9]);yline(c,1e-10,'k:','Tolerance','LineWidth',.8,'LabelVerticalAlignment','bottom','FontName','Times New Roman','FontSize',8);ylabel(c,'Maximum absolute residual');panel(c,'c');
d=nexttile(t);ratios=zeros(3,1);for j=1:3,ratios(j)=mean(T.width_ratio(T.constraint==j));end
hold(d,'on');for j=1:3,bar(d,j,ratios(j),.8,'FaceColor',rc(j,:),'EdgeColor',rc(j,:));end
yline(d,1,'k:','Equality','LineWidth',.8,'LabelVerticalAlignment','bottom','FontName','Times New Roman','FontSize',8);xticks(d,1:3);xticklabels(d,{'Rotation','Displacement','Stress'});ylabel(d,'Source / direct interval half-width');ylim(d,[0 max(1.25,max(ratios)*1.12)]);panel(d,'d');
formatExport(f,out,'E01_additive_smoother_null');

mc=[.3 .3 .35;0 .447 .698;.9 .48 0;0 .62 .45;.45 .25 .65];
marks={'x','s','o','d','^'};styles={'--','--','-','--','-'};
names=["Frozen","LowOnly","ReferenceOnly","Periodic","DecisionAdaptive"];
short={'Frozen','Low','Reference','Periodic','Adaptive'};
f=canvas();t=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
a=nexttile(t);s=S(S.query_budget==16,:);values=[s.mean_initial_seconds,s.mean_online_seconds,s.mean_uniform_final_check_seconds,s.mean_fit_seconds];
bh=bar(a,values,'stacked','EdgeColor','none');cc=[.78 .78 .78;.4 .4 .4;.92 .78 .48;.45 .55 .67];for k=1:4,bh(k).FaceColor=cc(k,:);end
xticks(a,1:5);xticklabels(a,short);xtickangle(a,25);ylabel(a,'Solver estimate + measured fit time (s)');ylim(a,[0 max(sum(values,2))*1.08]);
legend(a,bh,{'Initial','Online','Final check','Fitting'},'Location','southoutside','NumColumns',2,'Box','off','FontSize',7.5);panel(a,'a');
b=nexttile(t);hold(b,'on');h=gobjects(5,1);
for k=1:5,r=string(A.method)==names(k)&A.query_budget==16;h(k)=plot(b,A.posthoc_solver_plus_fit_seconds(r),100*A.conditional_regret(r),marks{k},'Color',mc(k,:),'MarkerSize',4,'LineWidth',.8);end
xlabel(b,'Post hoc solver estimate + fits (s)');ylabel(b,'Feasible mass gap (%)');ylim(b,[-2 55]);
legend(b,h,short,'Location','north','Box','off','FontSize',7.5);panel(b,'b');
c=nexttile(t);hold(c,'on');
for k=1:5,s=S(string(S.method)==names(k),:);[~,ii]=sort(s.query_budget);s=s(ii,:);plot(c,s.mean_posthoc_total_seconds,100*s.mean_conditional_regret,'LineStyle',styles{k},'Marker',marks{k},'Color',mc(k,:),'MarkerSize',4,'LineWidth',.9);end
xlabel(c,'Mean post hoc cost (s)');ylabel(c,'Mean feasible mass gap (%)');ylim(c,[-2 55]);panel(c,'c');
d=nexttile(t);hold(d,'on');bud=unique(E.query_budget);
for i=1:numel(bud),v=E.adaptive_minus_periodic_posthoc_total_seconds(E.query_budget==bud(i));startKey=plot(d,i+linspace(-.12,.12,numel(v))',v,'^','Color',mc(5,:),'MarkerSize',4,'LineWidth',.8);meanKey=plot(d,i,mean(v),'kd','MarkerFaceColor','k','MarkerSize',5);end
yline(d,0,'k:','LineWidth',.7);xlim(d,[.5 numel(bud)+.5]);ylim(d,[-.005 max(E.adaptive_minus_periodic_posthoc_total_seconds)*1.30]);lg=legend(d,[startKey meanKey],{'Individual start','Mean'},'Orientation','horizontal','Location','northeast','Box','off','FontSize',8);lg.ItemTokenSize=[14 12];xticks(d,1:numel(bud));xticklabels(d,string(bud));xlabel(d,'Additional query budget (R equivalents)');ylabel(d,'Adaptive minus periodic cost (s)');panel(d,'d');
formatExport(f,out,'E02_query_and_total_cost');

disp(out);
end
function f=canvas(),f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.4 14.6]);end
function panel(a,letter)
text(a,.015,.985,['(' letter ')'],'Units','normalized','FontName','Times New Roman','FontSize',10,'FontWeight','bold','HorizontalAlignment','left','VerticalAlignment','top','Clipping','off','Tag','PanelLabel');
end
function formatExport(f,out,name)
a=findall(f,'Type','axes');set(a,'FontName','Times New Roman','FontSize',9,'FontAngle','normal','TickLabelInterpreter','tex','LineWidth',.65,'TickDir','out','Box','off');tx=findall(f,'Type','text');set(tx,'FontName','Times New Roman','FontAngle','normal');set(findall(f,'Type','legend'),'Interpreter','tex','FontAngle','normal');set(f,'Renderer','painters');
labels=findall(f,'Tag','PanelLabel');set(labels,'FontSize',10,'FontWeight','bold');drawnow;[~,stem]=figure_output(name);p=fullfile(out,stem);if startsWith(name,'E01'),publication_figure(f,33);else,publication_figure(f,35);end;savefig(f,[p '.fig']);print(f,[p '.svg'],'-dsvg');exportgraphics(f,[p '.pdf'],'ContentType','vector');print(f,[p '.emf'],'-dmeta');close(f);
end
