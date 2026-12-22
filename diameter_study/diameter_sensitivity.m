function T = diameter_sensitivity(dataRoot,outfile)
folder=fileparts(mfilename('fullpath'));
if nargin<1, dataRoot=fileparts(folder); end
if nargin<2,out=fullfile(dataRoot,'outputs','diameter');if ~isfolder(out),mkdir(out);end;outfile=fullfile(out,'sensitivity.csv');end
r=fullfile(dataRoot,'research_base','research'); p=path; clean=onCleanup(@()path(p));
addpath(fullfile(r,'code'),fullfile(r,'pisa_model'),'-begin');
bench=readtable(fullfile(r,'sources','design_benchmarks','published_design_curves.csv'),'TextType','string');
cases=["Clay_D2","Sand_D2t_Dr55","Sand_D2t_Dr85"];
T=table; Href=zeros(1,3); Hlo=Href; Hhi=Href;
for i=1:3
    [x,y,dx,dy]=published_curve(bench,cases(i),'3D','ult');
    Href(i)=interp1(x,y,.875);
    Hlo(i)=interp1(x,y,.875-max(dx))-max(dy);
    Hhi(i)=interp1(x,y,min(max(x),.875+max(dx)))+max(dy);
end
for i=1:3
    [c,g]=design_config(cases(i));
    for mesh=[40 80]
        c.n_elements=mesh;
        if i<=2
            for t=[.091 .15]
                forces=Href(1)*(1:20)'/20;
                for section=["thin_wall","exact_annulus"]
                    cfg=c;cfg.section=char(section);
                    T=[T;response(cfg,g,t,forces,cases(i),"common",1)];
                end
            end
        end
        if mesh==80, continue, end
        T=[T;response(c,g,g(2),[Hlo(i);Href(i);Hhi(i)],cases(i),"digitisation",1)];
        cfg=c;cfg.section='exact_annulus';
        T=[T;response(cfg,g,g(2),Href(i),cases(i),"annulus",1)];
        for factor=[.8 .9 .95 1.05 1.1 1.2]
            cfg=c;
            if i==1
                cfg.soil.Su_Pa=c.soil.Su_Pa*factor;
                T=[T;response(cfg,g,g(2),Href(i),cases(i),"strength",factor)];
                cfg=c;cfg.soil.G0_Pa=c.soil.G0_Pa*factor;
            else
                dr=round(.55+.3*(i==3),2);
                cfg.soil_function=@(z)sand_mod(z,dr,factor);
            end
            T=[T;response(cfg,g,g(2),Href(i),cases(i),"modulus",factor)];
        end
        if i>1
            for Dr=round([-.05 .05]+.55+.3*(i==3),2)
                cfg=c;cfg.soil_function=@(z)pisa_dunkirk_soil(z,Dr);
                T=[T;response(cfg,g,g(2),Href(i),cases(i),"density",Dr)];
            end
        end
    end
end
writetable(T,outfile);
end
function s=sand_mod(z,d,f)
s=pisa_dunkirk_soil(z,d);s.G0_Pa=s.G0_Pa*f;
end
function tdata=response(c,g,t,H,id,scenario,factor)
D0=g(1);D=D0*1.1;h=g(4);L=g(3);n=numel(H);
[steps,~,ix]=unique([H;linspace(0,max(H),121)']);ix=ix(1:n);
v=nan(n,3);ang=v;sig=v;res=0;limits=nan(1,3);
for k=1:3
    d=D;if k==1,d=D0;end
    c.soil_diameter_m=D0;if k==3,c.soil_diameter_m=D;end
    a=pisa_assemble(c,d,t,L);
    if ismember(scenario,["strength","modulus","density"])
        cut=solve_pisa(c,d,t,L,struct('control','head_displacement','w_m',linspace(0,d/10,101)','eccentricity_m',h));
        assert(all(diff(cut.response.H_N)>0));
        limits(k)=cut.response.H_N(end)*1e-6;
        res=max(res,max(cut.response.relative_residual));
        if H(end)>cut.response.H_N(end),continue,end
    end
    rr=solve_pisa(c,d,t,L,struct('H_N',steps,'M_Nm',-h*steps));
    assert(rr.domain.all_in_domain && all(diff(rr.response.head_w_m)>0));
    res=max(res,max(rr.response.relative_residual));
    v(:,k)=rr.response.head_w_m(ix);ang(:,k)=abs(rr.response.head_theta_rad(ix))*180/pi;
    peak=max(abs(a.EI*a.B*rr.all_dofs(:,ix)),[],1)';
    sig(:,k)=peak*d/(2*a.I)*1e-6;
end
c.soil_diameter_m=D0;
rf=nan(n,1);
if all(isfinite(v(:,3))) && all(isfinite(v(:,2)))
[w,~,ix]=unique([v(:,3);linspace(0,max(v(:,3)),121)']);ix=ix(1:n);
rr=solve_pisa(c,D,t,L,struct('control','head_displacement','w_m',w,'eccentricity_m',h));
res=max(res,max(rr.response.relative_residual));
assert(all(diff(rr.response.H_N)>0) && res<c.relative_tolerance);
rf=100*(H./rr.response.H_N(ix)-1);
end
e=100*(v(:,2)./v(:,3)-1);
mu=100*(v(:,2)-v(:,3))./(v(:,1)-v(:,3));
s=ones(n,1);
tdata=table(repmat(id,n,1),repmat(scenario,n,1),factor*s,repmat(string(c.section),n,1),c.n_elements*s,t*s,H/1e6,v(:,1),v(:,2),v(:,3),rf,e,mu,ang(:,1),ang(:,2),ang(:,3),sig(:,1),sig(:,2),sig(:,3),v(:,1)<=D0/10,max(v(:,2:3),[],2)<=D/10,v(:,2)<=D0/10,res*s,...
    'VariableNames',{'profile','test','value','section','mesh','t_m','H_MN','v0_m','vF_m','vU_m','rF_pct','e_pct','mu_pct','theta0_deg','thetaF_deg','thetaU_deg','stress0_MPa','stressF_MPa','stressU_MPa','nominal_ok','pair_actual_ok','frozen_Ds_ok','max_residual'});
tdata.pair_actual_ok=all(v(:,2:3)<=D/10,2);
tdata.cap0_MN=limits(1)*s; tdata.capF_MN=limits(2)*s; tdata.capU_MN=limits(3)*s;
end
