function publication_figure(f,id)
if ~isnumeric(id)
    token=regexp(char(id),'^Fig(\d+)','tokens','once');
    assert(~isempty(token));id=str2double(token{1});
end
font='Times New Roman';
ink=[37 49 58]/255;
p.blue=[0 114 178]/255;
p.orange=[213 94 0]/255;
p.green=[0 134 100]/255;
p.rose=[177 79 135]/255;
p.violet=[112 67 153]/255;
p.ink=ink;p.mid=[88 105 119]/255;
p.gray=[108 123 136]/255;p.rule=[92 107 119]/255;
p.cases=[p.blue;p.orange;p.green;p.rose];
p.policy=[p.ink;p.blue;p.orange;p.green;p.violet];
p.c_names={'Clay D1','Clay D2','Sand 55%','Sand 85%'};
p.p_names={'Frozen','Low','Reference','Periodic','Adaptive'};
p.shapes={'o','s','d','^'};p.lines={'-','--','-.',':'};
drawnow;
delete(findall(f,'Type','legend'));
delete(findall(f,'Type','colorbar'));
delete(findall(f,'Tag','PublicationCanvasBoundary'));
delete(findall(f,'Tag','VectorColorbar'));
axesList=findall(f,'Type','axes');
N=numel(axesList);axs=gobjects(N,1);labels=gobjects(N,1);
for i=1:N
    a=axesList(i);t=findall(a,'Type','text');
    ix=find(arrayfun(@(q)ischar(q.String) && ~isempty(regexp(q.String,'^\([a-h]\)$','once')),t),1);
    assert(~isempty(ix),'Missing panel marker');
    t=t(ix);k=double(t.String(2))-96;
    axs(k)=a;labels(k)=t;
    a.XLimMode='manual';a.YLimMode='manual';
    a.Parent=f;
end
delete(findall(f,'Type','tiledlayout'));
f.Units='centimeters';pos=f.Position;H=pos(4)*18/pos(3);
if id==17,H=16;elseif id==32,H=7.4;elseif ismember(id,[31 34]),H=13;end
f.Position=[1 1 18 H];f.Color='w';f.Renderer='painters';
f.PaperUnits='centimeters';f.PaperSize=[18 H];f.PaperPosition=[0 0 18 H];f.PaperPositionMode='manual';
f.Units='points';w=f.Position(3);h=f.Position(4);
nr=1+(N>3);nc=N/nr;
floorGap=0;
if id==36
    floorGap=43;
    tx=findall(f,'type','textboxshape');
    for x=reshape(tx,1,[])
        x.Position=[.025 .02 .95 .104];x.Color=ink;x.FontName=font;x.FontSize=8.5;
    end
end
padL=0;if id==17,padL=13;end
cellW=(w-padL)/nc;cellH=(h-floorGap)/nr;
for k=1:N
    a=axs(k);row=ceil(k/nc);col=mod(k-1,nc)+1;
    left=38;right=10;bottom=33;top=16;
    if ismember(id,[16 20 28 33 36]),left=47;end
    if ismember(id,[18 31 35]),left=40;end
    if id==36,left=46;bottom=34;end
    if id==8||id==9,right=13;end
    if id==11,left=46;if row==1,bottom=35;end;end
    if id==32,left=39;right=7;end
    if id==17
        left=23;right=8;bottom=41;
        if col>1,a.YLabel.String='';end
        a.YTick=0:.2:1;
    end
    if id==31 && k==2,right=47;end
    if id==35 && k<=2,bottom=42;end
    if id==34 && k>=3,bottom=38;end
    a.Units='points';a.PositionConstraint='innerposition';
    a.Position=[padL+(col-1)*cellW+left,(nr-row)*cellH+floorGap+bottom,cellW-left-right,cellH-top-bottom];
    set(a,'FontUnits','points','FontSize',8.5,'FontName',font,'FontAngle','normal','FontWeight','normal',...
        'XColor',ink,'YColor',ink,'Color','w','Box','off','LineWidth',.65,'TickDir','out',...
        'XGrid','off','YGrid','off','XMinorGrid','off','YMinorGrid','off','TickLabelInterpreter','tex',...
        'TickLength',[2.2/max(a.Position(3:4)) .02]);
    if ~ismember(id,[34 35]),a.XTickLabelRotation=0;end
    if id==17,a.XTickLabelRotation=0;a.FontSize=8.35;end
    for txt=[a.XLabel,a.YLabel]
        set(txt,'FontUnits','points','FontName',font,'FontSize',9.15,'FontWeight','normal','Color',ink);
        if id==17,txt.FontSize=8.65;end
    end
    tag=labels(k);
    set(tag,'Units','normalized','Position',[0 1+1.6/a.Position(4) 0],...
        'VerticalAlignment','bottom','HorizontalAlignment','left','Clipping','off',...
        'Color',ink,'FontName',font,'FontWeight','bold','FontUnits','points','FontSize',10.5,'Tag','PanelLabel');
    v=flipud(allchild(a));v=v(~strcmp(get(v,'Type'),'text'));
    for j=1:numel(v)
        obj=v(j);
        switch obj.Type
            case 'line'
                obj.LineWidth=1.15;
                if ~strcmp(obj.Marker,'none'),obj.MarkerSize=4.35;end
                if strcmp(obj.LineStyle,':'),obj.LineWidth=1.25;end
            case 'bar'
                if ~strcmp(obj.EdgeColor,'none'),obj.EdgeColor=ink;obj.LineWidth=.48;end
            case 'errorbar'
                obj.LineWidth=.96;obj.CapSize=5.4;
            case 'constantline'
                obj.Color=p.rule;obj.LineWidth=.8;
        end
    end
    a.XLabel.String=strrep(a.XLabel.String,'utilization','utilisation');
    a.YLabel.String=strrep(a.YLabel.String,'Normalized','Normalised');
    choose_panel(a,v,id,k,p);
end
drawnow;
for k=1:N
    a=axs(k);
    if isempty(a.Legend),continue;end
    lg=a.Legend;lg.Units='points';r=lg.Position;b=a.Position;
    loc=lg.UserData;gap=3.4;
    x=b(1)+gap+loc(1)*(b(3)-r(3)-2*gap);
    y=b(2)+gap+loc(2)*(b(4)-r(4)-2*gap);
    lg.Position=[x y r(3:4)];lg.UserData=[];
end
annotation(f,'rectangle',[.001 .001 .998 .998],'Color','w','LineWidth',.1,'Tag','PublicationCanvasBoundary');
drawnow;
if id==31
    a=axs(2);b=a.Position;cb=colorbar(a);cb.Units='normalized';
    cb.Position=[(b(1)+b(3)+4)/w b(2)/h 9/w b(4)/h];a.Position=b;
    cb.Label.String='Peak reference utilisation';cb.Ticks=[.5 1 1.5];drawnow;
    stage.vector_colorbars(f);
    ct=findall(f,'Tag','VectorColorbar');ct.XColor=ink;ct.YColor=ink;ct.FontSize=8.25;ct.YLabel.FontSize=8.8;
end
for k=1:N,axs(k).Units='normalized';end
for lg=reshape(findall(f,'Type','legend'),1,[]),lg.Units='normalized';end
drawnow;
polish_figure(f,id);
end

function key(a,v,labels,pos,ncol,token)
if nargin<5,ncol=1;end
if nargin<6,token=19;end
assert(numel(v)==numel(labels));
for j=1:numel(v),v(j).HandleVisibility='on';end
lg=legend(a,v(:)',labels,'Location','northeast','FontName','Times New Roman','Interpreter','tex',...
    'FontSize',8.45,'NumColumns',ncol,'Box','off','Color','none','TextColor',[37 49 58]/255,'AutoUpdate','off');
lg.ItemTokenSize=[token 10.6];lg.Units='points';lg.UserData=pos;
if isprop(lg,'Direction'),lg.Direction='normal';end
end

function apply_series(h,colors,markers,styles)
for j=1:numel(h)
    if strcmp(h(j).Type,'bar')
        h(j).FaceColor=colors(j,:);
    elseif strcmp(h(j).Type,'scatter')
        h(j).CData=colors(j,:);
        if nargin>=3,h(j).Marker=markers{j};end
    else
        h(j).Color=colors(j,:);
        if nargin>=3 && ~isempty(markers),h(j).Marker=markers{j};end
        if nargin>=4 && ~isempty(styles),h(j).LineStyle=styles{j};end
    end
end
end

function choose_panel(a,v,id,k,p)
nw=[0 1];ne=[1 1];sw=[0 0];se=[1 0];top=[.5 1];
B=p.blue;O=p.orange;T=p.green;M=p.rose;K=p.ink;
switch id

    case 4
        if k<=2
            apply_series(v,p.cases);
            for j=1:4,v(j).SizeData=32;end
            v(2).SizeData=62;v(2).LineWidth=1.1;
            anchor=sw;if k==2,anchor=nw;end
            key(a,v,{'Clay design','Sand design','Cowden pair','Dunkirk pair'},anchor,1,13);
        elseif k==3
            v(1).FaceColor=B;a.YTick=0:5;
        else
            v(1).Color=p.rule;v(1).LineWidth=1;
            v(2).CData=B;v(3).CData=O;v(3).Marker='s';
            a.YLim=[.6 7.5];a.YTick=1:7;
            key(a,v,{'Calibration bounds','Design','Field'},top,3,14);
        end
    case 5
        a.YLim=[-.5 20.5];a.YTick=0:5:20;
        if k<=2
            apply_series(v,[B;T]);v(2).MarkerSize=3.3;
            key(a,v,{'Offshore reference','Cowden interpretation'},sw);
        elseif k==3
            apply_series(v,[T;M;p.gray]);v(3).MarkerSize=3.3;
            key(a,v,{'Offshore 55%','Offshore 85%','Dunkirk interpretation'},sw);
        else
            v(1).Color=B;v(1).CapSize=2.8;
            key(a,v,{'Graphical reading range'},sw);
        end
    case {6,7,8,9}
        v(1).Color=K;v(1).LineWidth=1.06;
        v(2).Color=[.48 .54 .59];v(2).LineStyle='--';v(2).LineWidth=.96;
        v(3).Color=B;v(3).LineWidth=1.38;
        uistack(v(2),'top');
        if id<=7,anchor=se;else,anchor=nw;end
        key(a,v,{'Published 3D','Published 1D','Four reactions'},anchor);
    case 10
        if k<=2
            v(1).Color=B;v(1).MarkerFaceColor=B;v(1).MarkerSize=4.8;
            a.YLim=[-.45 12.5];a.YTick=0:2:10;
            key(a,v,{'NMAE and reading range','10% screen'},top,2,16);
        elseif k==3
            a.XLim=[.91 4.09];a.YLim=[-4 8.45];a.YTick=-4:2:8;
            apply_series(v(1:2),[B;O],{'o','s'},{'-','--'});
            key(a,v(1:2),{'Small displacement','Large displacement'},sw);
        else
            apply_series(v,[O;T]);
            key(a,v,{'0.5{\it H}_{ref}','{\it H}_{ref}'},ne,1,14);
        end
    case 11
        if k==1
            apply_series(v,p.cases);a.YLim=[0 1.23];a.YTick=0:.2:1;
            key(a,v,{'{\it p}','{\it m}','{\it H}_{B}','{\it M}_{B}'},top,4,15);
        elseif k==2
            apply_series(v,[B;T]);a.YLim=[-.5 1.75];a.YTick=-.5:.5:1.5;
            key(a,v,{'Distributed force','Base shear'},top,2,16);
        else
            apply_series(v,p.cases,[],p.lines);a.YLim=[0 1.01];
            if k==4,a.XLim=[-70 2];a.XTick=-70:10:0;end
            key(a,v,p.c_names,nw);
        end
    case 12
        apply_series(v(1:2),[B;O]);a.YLim=[0 1.36];a.YTick=0:.2:1.2;
        key(a,v,{'{\it D}/10000','{\it D}/10','Reference ratio = 1'},top,3,15);
    case 13
        apply_series(v,[B;O;T],[],{'-','--','-.'});
        key(a,v,{'Thin wall, Timoshenko','Euler-Bernoulli limit','Annulus, Timoshenko'},se,1,17);
    case 14
        crosses=arrayfun(@(q)strcmp(q.Marker,'x'),v);
        x=v(crosses);h=v(~crosses);
        for q=reshape(x,1,[]),q.Color=[.06 .09 .12];q.MarkerSize=5.5;q.LineWidth=1.06;end
        for q=reshape(h,1,[]),q.MarkerSize=3.85;end
        if ~isempty(x),uistack(x,'top');end
        a.XLim=[.888 1.112];a.XTick=.9:.05:1.1;
        lim=[.5 2.6;.45 2.91;.54 1.79;.72 1.63];a.YLim=lim(k,:);
        key(a,[h([1 3 5]);x(1);h([2 4 6])],{'Updated, 0.1','Updated, 0.5','Updated, 1.0','Outside calibration','Frozen, 0.1','Frozen, 0.5','Frozen, 1.0'},ne,2,18);
    case 15
        h=v(strcmp(get(v,'Type'),'line'));ix=arrayfun(@(q)strcmp(q.Marker,'x'),h);
        x=h(ix);h=h(~ix);
        apply_series(h,[B;O;T],{'o','s','^'},{'-','--','-.'});
        for q=reshape(x,1,[]),q.Color=[.06 .09 .12];q.MarkerSize=5.7;q.LineWidth=1.1;end
        if ~isempty(x),uistack(x,'top');end
        a.XLim=[.888 1.112];a.XTick=.9:.05:1.1;
        if k<=2,a.YLim=[-62 65];a.YTick=-60:20:60;else,a.YLim=[-33 34];a.YTick=-30:10:30;end
        key(a,[h;x(1)],{'0.1{\it H}_{ref}','0.5{\it H}_{ref}','{\it H}_{ref}','Outside calibration'},nw);
    case 16
        apply_series(v(1:2),[B;O]);v(3).Color=K;v(3).MarkerSize=4.9;
        a.YLim(2)=a.YLim(2)*1.055;
        key(a,v,{'Beam term','Soil term','Central difference'},nw,1,15);
    case 17
        a.YLim=[-.16 1.02];
        a.XLim=a.XLim+[-1 1]*.035*diff(a.XLim);
        v(1).Color=B;v(2).Color=O;v(2).LineStyle='-.';
        if k<=4
            key(a,v,{'{\it p}','{\it m}'},[.5 1],2,14);
        else
            v(3).Color=T;
            key(a,v,{'{\it p}','{\it m}','Sum'},[.5 1],3,11);
        end
    case 18
        apply_series(v(1:4),p.cases,p.shapes,p.lines);
        a.XLim=[.02 1.045];a.XTick=[.1 .5 1];
        if k==1
            a.YLim(2)=a.YLim(2)*1.11;anchor=nw;
        else
            anchor=se;
        end
        key(a,v(1:4),p.c_names,anchor);
    case 19
        v(1).Color=K;
        if k<=2,types={'0.8{\it s}_{u}','1.2{\it s}_{u}'};else,types={'{\it D}_{r} - 0.05','{\it D}_{r} + 0.05'};end
        key(a,v,[{'Nominal','0.8{\it G}_{0}','1.2{\it G}_{0}'} types],se,1,18);
    case 20
        apply_series(v(1:2),[B;O],{'o','s'},{'-','--'});a.XLim=[1 245];a.XTick=[1 10 100];
        if k==1,a.YLim=[2.4e-6 1.05e-4];else,a.YLim=[5.6e-6 8.2e-5];end
        key(a,v,{'C1','C4','Half the last reported digit'},top,3,16);
    case {21,22}
        for j=1:numel(v)-3,v(j).Color=[.48 .54 .59];v(j).LineWidth=.72;end
        v(end-2).LineWidth=1.27;v(end).MarkerSize=5.1;v(end).Color=K;
        if k<=2
            anchor=[.74 .13];if id==22,anchor=[.56 .22];end
            lab='Published force';
        else
            anchor=nw;lab='Force from stiffness';
        end
        key(a,v(end-3:end),{'Field history','Four reactions','{\it p} only',lab},anchor,1,17);
    case 23
        apply_series(v(1:2),[B;O]);a.YLim=[-35 22];a.YTick=-30:10:20;
        key(a,v([1 2 4]),{'Four reactions','{\it p} only','\pm10% screen'},top,3,14);
    case 24
        apply_series(v(1:2),[B;O],{'o','s'},{'-','--'});
        if k<=2,lab={'DL1','DL2'};else,lab={'CL1','CL2'};end
        anchor=[1 .89];if k==2,anchor=se;end
        a.YLim=a.YLim+[-.045 .05]*diff(a.YLim);
        key(a,v(1:2),lab,anchor);
    case 25
        v(1).Color=p.rule;v(1).LineWidth=1;v(2).Color=K;v(end).Color=K;v(end).MarkerFaceColor=K;
        if k<=2
            a.YLim=[-30 60];a.YTick=-20:20:40;
            key(a,v([1 2 4 5 6]),{'10% window','Field metrics','0.8{\it G}_{0}','1.2{\it G}_{0}','Nominal'},top,3,13);
        else
            a.YLim=[-30 60];
            a.YTick=-20:20:40;
            key(a,v([1 2 4 5 7 8 9]),{'10% window','Field metrics','0.8{\it G}_{0}','1.2{\it G}_{0}','0.8{\it s}_{u}','1.2{\it s}_{u}','Nominal'},top,4,12);
        end
    case 26
        if mod(k,2),lab={'DL1','DL2'};else,lab={'CL1','CL2'};end
        key(a,v,lab,nw);
    case 27
        apply_series(v,p.cases);a.YLim=[0 1.22];a.YTick=0:.2:1;
        key(a,v,{'{\it p}','{\it m}','{\it H}_{B}','{\it M}_{B}'},top,4,15);
    case 28
        if k<=2
            apply_series(v(1:2),[B;O],{'o','s'},{'-','--'});
            a.YLim(2)=max(a.YLim(2),.82);
            key(a,v,{'Sand C1','Sand C4','0.1% screen'},top,3,16);
        else
            apply_series(v,p.cases,p.shapes,p.lines);
            a.YLim(2)=a.YLim(2)*2.25;
            key(a,v([1 3 2 4]),{'DL1, PISA','CL1, PISA','DL1, API 36°','CL1, Matlock'},ne,2,17);
        end
    case 29
        v(1).Color=K;
        key(a,v([3 4 5 1 2]),{'Low','Middle','High','Published 3D','Four reactions'},se,2,18);
    case 30
        v(1).Color=p.rule;v(1).LineWidth=.95;v(2).Color=K;
        if k<=2
            labels={'0.004','0.005','0.007'};anchor=sw;
            a.YLim=[-50 14];a.XLim(1)=-13;
        else
            labels={'32°','36°','40°'};anchor=ne;
            a.XLim=[-80 42];a.XTick=-80:20:40;
            if k==3,a.YLim=[-22 95];else,a.YLim=[-52 16];anchor=se;end
        end
        key(a,v([1 2 3 5 6 7]),[{'10% window','Published 3D','Four reactions'} labels],anchor,2,12);

    case 31
        switch k
            case 1
                apply_series(v,p.cases(1:3,:),{'o','s','^'});
                for j=1:3,v(j).MarkerFaceAlpha=1;v(j).SizeData=14;end
                a.XLim=[7.94 11.06];a.YLim=[57 162];a.YTick=60:20:140;
                key(a,v,{'Development','Calibration','Test'},top,3,11);
            case 2
                a.XLim=[34.5 60.5];a.YLim=[400 2150];a.YTick=500:500:2000;
            case 3
                apply_series(v(1:3),p.cases(1:3,:),[],{'-','--','-.'});
                a.XLim=[0 1.69];a.XTick=0:.5:1.5;a.YLim=[0 1.03];
                key(a,v,{'Rotation','Displacement','Stress','Limit'},se,1,13);
            case 4
                apply_series(v,[p.cases(1:3,:);p.violet]);a.YLim=[0 35];
        end
    case 32
        a.XTick=0:.25:1;
        if k<=2
            apply_series(v,[p.cases(1:3,:);p.violet],{'s','d','o','^'},{'--',':','-','-.'});
            a.XLim=[0 1.04];a.YLim=a.YLim+[-.032 .06]*diff(a.YLim);
            key(a,v,{'Low proxy','Global correction','Direct reference','Source correction'},nw,1,15);
        else
            v(1).Color=p.violet;v(1).LineWidth=.92;v(1).MarkerSize=3.6;
            a.XLim=[0 1.04];key(a,v(1),{'Interval'},sw,1,15);
        end
    case 33
        if k<=2
            apply_series(v(1:3),p.cases(1:3,:));
            for j=1:3,v(j).MarkerSize=3.1;v(j).LineWidth=.76;end
            if k==1
                v(4).Color=K;v(4).LineWidth=.86;
                key(a,v,{'Rotation','Displacement','Stress','Equality'},nw,1,15);
            else
                a.YLim=[5e-17 1e-9];v(4).Label='Tolerance';v(4).FontName='Times New Roman';v(4).FontSize=8.45;v(4).LabelVerticalAlignment='bottom';
                key(a,v(1:3),{'Rotation','Displacement','Stress'},top,3,14);
            end
        elseif k==3
            v(1).MarkerFaceColor=p.violet;v(1).Color=K;v(2).Label='';
            key(a,v,{'Maximum residual','Tolerance'},top,2,14);
        else
            apply_series(v(1:3),p.cases(1:3,:));v(4).Label='';
            key(a,v(4),{'Equality'},ne,1,17);
        end
    case 34
        marks={'x','s','o','d','^'};
        if k==3
            apply_series(v,p.policy,marks);v(1).MarkerEdgeColor=K;v(1).LineWidth=1.2;
            a.YLim=[-4 86];a.XTickLabelRotation=18;
        else
            apply_series(v,p.policy,marks,{'--','--','-','-.','-'});
            if k==1
                a.YLim=[-.06 1.22];a.YTick=0:.2:1;anchor=nw;
            elseif k==2
                a.YLim=[-2 53];anchor=[.5 .68];
            else
                a.YLim=[-.006 .129];anchor=nw;
            end
            if k<3,a.XLim=[2.6 26];a.XTick=[8 16 24];end
            if k==2,key(a,v,p.p_names,anchor,2,16);else,key(a,v,p.p_names,anchor,1,16);end
        end
    case 35
        if k==1
            apply_series(v,[.74 .81 .86;.27 .37 .46;.87 .57 .16;.12 .54 .49]);
            a.YLim=[0 .82];a.YTick=0:.2:.8;a.XTickLabelRotation=18;
            key(a,v,{'Initial','Online','Final check','Fitting'},top,2,13);
        elseif k==2||k==3
            apply_series(v,p.policy);
            if k==2
                for j=1:5,v(j).LineWidth=.95;end
                anchor=[.46 .93];
            else
                v(4).LineStyle='-.';anchor=ne;
            end
            key(a,v,p.p_names,anchor,1,16);
        else
            for j=1:2:5,v(j).Color=p.violet;v(j+1).Color=K;v(j+1).MarkerFaceColor=K;v(j+1).MarkerSize=5.5;end
            key(a,v(1:2),{'Individual start','Mean'},ne,2,13);
        end
    case 39
        if k<=2
            v(1).Color=p.rule;v(1).LineWidth=1.1;
            apply_series(v(2:3),[B;O],{'o','s'},{'-','--'});
            key(a,v([2 3 1]),{'Updated','Frozen','Matched load'},top,3,18);
        else
            apply_series(v,p.cases(2:4,:));
            key(a,v,p.c_names(2:4),top,3,12);
        end
    case 38
        apply_series(v,p.cases);a.YLim=[0 140];a.YTick=0:20:100;
        key(a,v,{'{\it p}','{\it m}','{\it H}_{B}','{\it M}_{B}'},top,4,15);
    case 37
        if k<=2
            apply_series(v,[B;O]);a.YLim=[0 48];a.YTick=0:10:40;
            key(a,v,{'Updated','Frozen'},top,2,17);
        else
            apply_series(v,p.cases);a.YLim=[0 124];a.YTick=0:20:100;
            key(a,v,{'{\it p}','{\it m}','{\it H}_{B}','{\it M}_{B}'},top,4,15);
        end
    case 36
        if k==1
            key(a,v(end-1:end),{'40 elements','80 elements'},sw,1,11);
        elseif k==2
            key(a,v(end-1:end),{'Updated','Frozen'},ne,1,11);
        end
        for h=reshape(v,1,[])
            if ~strcmp(h.Type,'line')||any(isnan(h.XData)),continue;end
            m=round(mean(h.XData));h.Color=p.cases(m,:);
            if ~ischar(h.MarkerFaceColor),if ~isequal(h.MarkerFaceColor,[1 1 1]),h.MarkerFaceColor=h.Color;end,end
        end
    otherwise
        error('Unknown figure %d',id);
end
end
