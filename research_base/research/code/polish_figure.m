function polish_figure(f,id)
ink=[37 49 58]/255; 
panels=findall(f,'Tag','PanelLabel');
for tag=reshape(panels,1,[])
    if ~isgraphics(tag,'text'),continue;end
    ax=tag.Parent;
    set(tag,'FontName','Times New Roman','FontSize',10.5,'FontWeight','bold',...
        'Color',ink,'HorizontalAlignment','left','VerticalAlignment','bottom');
    ax.Title.String='';
    ax.Title.Visible='off';
    lg=ax.Legend;
    if ~isempty(lg)
        lg.TextColor=ink;

    end
    switch id
        case {6,7,8,9}
            for h=reshape(findall(ax,'Type','line'),1,[])
                if strcmp(h.LineStyle,'--') && numel(h.XData)>4
                    ii=find(isfinite(h.XData) & isfinite(h.YData));
                    dx=(max(h.XData(ii))-min(h.XData(ii)))/diff(ax.XLim);
                    dy=(max(h.YData(ii))-min(h.YData(ii)))/diff(ax.YLim);
                    values=h.XData(ii);
                    if dy>dx,values=h.YData(ii);end
                    targets=linspace(min(values),max(values),7);
                    [~,idx]=min(abs(values(:)-targets(2:end-1)),[],1);
                    h.Marker='o'; h.MarkerSize=3.6; h.MarkerFaceColor='w';
                    h.MarkerIndices=unique(ii(idx));
                    h.Color=[85 102 117]/255;
                end
            end
        case 14
            if ~isempty(lg)
                unit=lg.Units; lg.Units='points'; r=lg.Position;
                lg.ItemTokenSize=[25 10.6];lg.Position=[r(1)-14 r(2) r(3)+14 r(4)];lg.Units=unit;
            end
        case {13,19,26}
            for h=reshape(findall(ax,'Type','line'),1,[])
                if id==13 && strcmp(h.LineStyle,'-.')
                    h.Marker='d';
                elseif id==19 && isequal(h.Color,ink)
                    h.Marker='o';
                elseif id==26 && strcmp(h.LineStyle,'--')
                    h.Marker='s';
                else
                    continue
                end
                h.MarkerSize=3.6;h.MarkerFaceColor='w';
                ii=find(isfinite(h.XData) & isfinite(h.YData));
                ii=ii(h.XData(ii)>=ax.XLim(1) & h.XData(ii)<=ax.XLim(2) & ...
                      h.YData(ii)>=ax.YLim(1) & h.YData(ii)<=ax.YLim(2));
                if numel(ii)<3,h.Marker='none';continue;end
                values=h.XData(ii);
                if id==26,values=h.YData(ii);end
                targets=linspace(min(values),max(values),8);
                [~,idx]=min(abs(values(:)-targets(2:end-1)),[],1);
                h.MarkerIndices=unique(ii(idx));
            end
        case 20
            ax.YLabel.String='Absolute force difference (MN)';
        case 25
            ax.XLabel.String='Secant stiffness error (%)';
        case 33
            if strcmp(tag.String,'(b)'),ax.XLabel.String='Test geometry index';end
        case 35
            if ismember(tag.String,{'(b)','(c)'})
                marks={'x','s','o','d','^'};styles={'--','--','-','-.','-'};
                series=flipud(findall(ax,'Type','line'));
                if numel(series)==5
                    for j=1:5
                        series(j).Marker=marks{j};
                        if strcmp(tag.String,'(c)'),series(j).LineStyle=styles{j};end
                    end
                end
            end
    end
end
if id==36
    for t=reshape(findall(f,'Type','textboxshape'),1,[])
        t.String=strrep(t.String,'Diagnostic retries used a residual tolerance of','Repeat solutions used a residual tolerance of');
    end
end
drawnow;
end
