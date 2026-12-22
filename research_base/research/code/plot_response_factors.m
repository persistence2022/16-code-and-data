function plot_response_factors(folder,out)
if ~isfolder(out),mkdir(out);end
q=readtable(fullfile(folder,'response_factors.csv'),'TextType','string');
s=readtable(fullfile(folder,'tangent_samples.csv'),'TextType','string');
q=q(q.elements==40 & q.D_ratio==1.1 & q.in_domain==1,:);
assert(height(q)==9)
ids=["Clay_D2","Sand_D2t_Dr55","Sand_D2t_Dr85"];
f=figure('Visible','off','Units','centimeters','Position',[1 1 18 12.2],'Color','w','Renderer','painters');
restore=onCleanup(@()close(f));
set(f,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman',...
    'defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesLineWidth',.7,...
    'defaultLineLineWidth',1.25,'defaultAxesTickDir','out','defaultAxesBox','off',...
    'defaultLegendBox','off','defaultLegendFontSize',8.5);
tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
for k=1:4
 a=nexttile;
 if k<=2
    d=s(s.case_id==ids(k) & s.load_fraction==1 & s.D_ratio==1.1,:);
    r=q(q.case_id==ids(k) & q.load_fraction==1,:);
    hold(a,'on');
    plot(a,[1 r.vF_m/r.vU_m],[1 1],':');
    for j=["Updated","Frozen"]
       p=sortrows(d(d.branch==j,:),'position');
       assert(abs(p.v_m(1)/r.vU_m-1)<1e-10 && abs(p.v_m(end)/r.vF_m-1)<1e-10);
       plot(a,p.v_m/r.vU_m,p.force_N/r.H_N,'Marker','o','MarkerIndices',[1 height(p)],'MarkerFaceColor','w');
    end
    a.XLim=[.96 1.60];a.XTick=1:.1:1.6;a.YLim=[.89 1.155];a.YTick=.90:.05:1.1;
    xlabel(a,'Imposed displacement {\it v}/{\it v}_{U}');ylabel(a,'Force {\it H}_{\it j}/{\it H}_{ref}');
 else
    vals=zeros(3,3);
    for j=1:3
       t=sortrows(q(q.case_id==ids(j),:),'load_fraction');
       assert(isequal(t.load_fraction,[.1;.5;1]));
       if k==3,vals(:,j)=t.rF_pct;else,vals(:,j)=t.aF;end
    end
    bar(a,1:3,vals,.93,'grouped','EdgeColor',[.15 .2 .23]);
    a.XLim=[.48 3.52];a.XTick=1:3;a.XTickLabel={'0.1','0.5','1.0'};
    xlabel(a,'Load fraction {\it H}/{\it H}_{ref}');
    if k==3
       a.YLim=[0 12];a.YTick=0:2:10;
       ylabel(a,'Force contrast at {\it v}_{U} (%)');
    else
       a.YLim=[0 9.6];a.YTick=0:2:8;
       ylabel(a,'Secant-to-chord stiffness ratio');
    end
 end
 text(a,0,1,['(' char(96+k) ')'],'Units','normalized','FontWeight','bold','Tag','PanelLabel');
end
publication_figure(f,39);
file=fullfile(out,'Figure_20');
savefig(f,[file '.fig']);
exportgraphics(f,[file '.pdf'],'ContentType','vector','BackgroundColor','white');
print(f,[file '.emf'],'-dmeta');
print(f,[file '.svg'],'-dsvg','-painters');
end
