function plot_finite_update(folder,out)
if ~isfolder(out),mkdir(out);end
q=readtable(fullfile(folder,'finite_update.csv'),'TextType','string');
ids=["Clay_D2","Sand_D2t_Dr55"];
ink=[37 49 58]/255;
palette=[0 114 178;213 94 0;0 134 100;177 79 135;178 196 210]/255;
terms={'{\it p}','{\it m}','{\it H}_{B}','{\it M}_{B}','Steel'};
font='Times New Roman';
f=figure('Visible','off','Units','centimeters','Position',[1 1 18 15.8],...
    'Color','w','Renderer','painters','NumberTitle','off','Name','');
restore=onCleanup(@()close(f));
f.PaperUnits='centimeters';f.PaperSize=[18 15.8];f.PaperPosition=[0 0 18 15.8];
f.PaperPositionMode='manual';f.Units='points';
cw=f.Position(3)/2;ch=f.Position(4)/3;
for k=1:6
 col=mod(k-1,2);row=ceil(k/2);
 s=sortrows(q(q.case_id==ids(col+1),:),'load_fraction');
 assert(height(s)==3 && all(s.subintervals>=16 & s.relative_closure<=1e-3 & s.relative_refinement<=1e-3 & s.relative_step_change<=5e-4 & s.nominal_in_domain & s.path_in_domain & s.soil_first_in_domain));
 assert(max(abs(s.load_fraction-[.1;.5;1]))<1e-12)
 total=s.v_nominal_m-s.v_updated_m;
 steel=s.v_nominal_m-s.v_frozen_m;
 extra=s.v_frozen_m-s.v_updated_m;
 soil=[s.p_m s.m_m s.HB_m s.MB_m];
 assert(all(extra>0 & steel>0) && all(soil(:)>0))
 assert(max(abs(sum(soil,2)./extra-1))<=1e-3)
 assert(max(abs(100*extra./total-s.missed_pct))<1e-8)
 switch row
  case 1
   v=100*[total steel]./s.v_nominal_m;
   names={'Updated','Frozen'};
   label='Reduction / {\it v}_{0} (%)';
   scale=[0 40];ticks=0:10:40;
  case 2
   v=100*soil./extra;
   names=terms(1:4);
   label='Share of ({\it v}_{F} - {\it v}_{U}) (%)';
   scale=[0 102];ticks=0:20:100;
  case 3
   v=100*[soil steel]./total;
   names=terms;
   label='Share of ({\it v}_{0} - {\it v}_{U}) (%)';
   scale=[0 102];ticks=0:20:100;
 end
 pos=[cw*col+38 ch*(3-row)+32 cw-48 ch-52];
 a=axes('Parent',f,'Units','points','Position',pos,'PositionConstraint','innerposition');
 if row==1
  b=bar(a,1:3,v,.88,'grouped');
 else
  b=bar(a,1:3,v,.62,'stacked');
 end
 for j=1:numel(b)
  set(b(j),'FaceColor',palette(j,:),'LineWidth',.48,'EdgeColor',ink,'DisplayName',names{j});
 end
 set(a,'FontUnits','points','FontName',font,'FontSize',8.5,'Color','w','XColor',ink,...
    'YColor',ink,'Box','off','TickDir','out','LineWidth',.65,'XGrid','off','YGrid','off',...
    'XLim',[.45 3.55],'XTick',1:3,'XTickLabel',{'0.1','0.5','1.0'},'YLim',scale,...
    'YTick',ticks,'TickLength',[2.2/pos(3) .02],'TickLabelInterpreter','tex');
 xlabel(a,'Load fraction {\it H}/{\it H}_{ref}','FontName',font,'FontSize',9.15,'Color',ink);
 ylabel(a,label,'FontName',font,'FontSize',9.15,'Color',ink);
 text(a,0,1+2.5/pos(4),['(' char(96+k) ')'],'Units','normalized','FontName',font,...
    'FontSize',10.5,'FontWeight','bold','Color',ink,'Clipping','off',...
    'VerticalAlignment','bottom','HorizontalAlignment','left','Tag','PanelLabel');
 if row>1
  for i=1:3
   [amount,j]=max(v(i,1:4));
   y=sum(v(i,1:j))-amount/2;
   text(a,i,y,sprintf('%.1f',amount),'Color','w','FontName',font,'FontSize',8.5,...
     'HorizontalAlignment','center','VerticalAlignment','middle','FontWeight','bold',...
     'Tag','SoilShare');
  end
 end
 lg=legend(a,b,names,'Box','off','Color','none','TextColor',ink,'FontName',font,...
   'FontSize',8.45,'NumColumns',numel(b),'AutoUpdate','off','Interpreter','tex');
 lg.ItemTokenSize=[15 10.6];lg.Units='points';
 if isprop(lg,'Direction'),lg.Direction='normal';end
 drawnow
 dim=lg.Position(3:4);
 lg.Position=[pos(1)+.5*(pos(3)+14-dim(1)) pos(2)+pos(4)+9-dim(2)/2 dim];
 a.Position=pos;
 a.Units='normalized';lg.Units='normalized';
end
annotation(f,'rectangle',[.001 .001 .998 .998],'Color','w','LineWidth',.1,'Tag','PublicationCanvasBoundary');
drawnow
file=fullfile(out,'Figure_19');
savefig(f,[file '.fig']);
exportgraphics(f,[file '.pdf'],'ContentType','vector','BackgroundColor','white');
print(f,[file '.emf'],'-dmeta');
print(f,[file '.svg'],'-dsvg','-painters');
end
