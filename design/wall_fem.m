function [ends,paths] = wall_fem()
root = fileparts(fileparts(mfilename('fullpath')));
research = fullfile(root,'research_base','research');
original = path;
restore = onCleanup(@()path(original));
addpath(fullfile(research,'code'),fullfile(research,'pisa_model'),'-begin');
out = fullfile(root,'outputs','design');
if ~isfolder(out), mkdir(out); end
Href = 21885572.4205542;
Hbase = sort([linspace(0,Href,121)'; 10.3e6; 12.3e6]);
Hstrength = sort([linspace(0,14e6,121)'; 10.3e6; 12.3e6; .55*Href]);
ends = table;
paths = table;
for profile = ["Clay_D2","Sand_D2t_Dr55"]
    [base,g] = design_config(profile);
    d = 1.1*g(1); L = g(3); h = g(4);
    for t = [.138]
        for section = ["thin_wall","exact_annulus"]
            factors = 1;
            if t==.150 && section=="thin_wall" && profile=="Clay_D2"
                factors = [1,.90,1.05];
            end
            for mesh = [40,80]
                for su = factors
                    cfg = base; cfg.section = char(section); cfg.n_elements = mesh;
                    H = Hbase;
                    if su~=1
                        H = Hstrength;
                        cfg.soil.Su_Pa = su*base.soil.Su_Pa;
                    end
                    for branch = ["frozen","updated"]
                        if branch=="frozen", cfg.soil_diameter_m=g(1); else, cfg.soil_diameter_m=d; end
                        key = table(profile,round(t*1000),section,mesh,su,branch,...
                            'VariableNames',{'profile','wall_mm','section','elements','su_factor','branch'});
                        [e,b] = one_branch(cfg,d,t,L,h,H);
                        ends = [ends; [key,e]];
                        paths = [paths; [repmat(key,height(b),1),b]];
                    end
                end
            end
        end
    end
end
writetable(ends,fullfile(out,'fe_endpoints.csv'));
writetable(paths,fullfile(out,'fe_force_paths.csv'));
end

function [endpoint,curve] = one_branch(cfg,d,t,L,h,H)
a = pisa_assemble(cfg,d,t,L);
model = solve_pisa(cfg,d,t,L,struct('H_N',H,'M_Nm',-h*H));
assert(model.domain.all_in_domain)
v = model.response.head_w_m*1000;
theta = abs(rad2deg(model.response.head_theta_rad));
stress = max(abs(a.EI*a.B*model.all_dofs),[],1)'*d/(2*a.I)*1e-6;
assert(all(diff(v)>0) && all(diff(theta)>0) && all(stress<345))
assert(max(v)<100*min(d,a.soil_diameter_m))
pass = v<=70 & theta<=.25 & stress<=345;
curve = table(H*1e-6,v,theta,stress,pass,...
    'VariableNames',{'H_MN','v_mm','abs_theta_deg','peak_stress_MPa','joint_pass'});
values = [v theta];
targets = [.070, -deg2rad(.25)];
limits = [70, .25];
results = zeros(2,4);
for j = 1:2
    i = find(values(:,j)>=limits(j),1);
    assert(~isempty(i) && i>1)
    [q,loadN] = prescribe(cfg,a,d,h,j,targets(j),model.all_dofs(:,i-1),H(i-1));
    assert(loadN>=H(i-1)-1 && loadN<=H(i)+1)
    peak = max(abs(a.EI*a.B*q))*d/(2*a.I)*1e-6;
    results(j,:) = [loadN*1e-6, q(1)*1e3, abs(rad2deg(q(2))), peak];
end
[limit,i] = min(results(:,1));
terms = ["displacement","rotation"];
assert(results(i,2)<=70+1e-6 && results(i,3)<=.25+1e-9 && max(results(:,4))<345)
endpoint = table(results(1,1),results(1,3),results(2,1),results(2,2),terms(i),limit,results(i,4),...
    'VariableNames',{'H_70mm_MN','theta_at_70mm_deg','H_0p25deg_MN','v_at_0p25deg_mm',...
    'control','H_joint_MN','peak_stress_joint_MPa'});
end

function [q,H] = prescribe(cfg,a,d,h,j,target,q,H)
free = setdiff(1:a.ndof,j);
P = a.S(:,free);
pattern = zeros(a.ndof,1); pattern(1:2) = [1;-h];
q(j) = target;
for k = 1:cfg.max_iterations
    F = pattern*H;
    [R,J] = pisa_residual(cfg,a,d,q,F);
    scaled = a.S'*R;
    if norm(scaled,inf) < cfg.relative_tolerance*max(1,norm(a.S'*F,inf))
        return
    end
    A = [a.S'*J*P,-a.S'*pattern*cfg.load_scale_N];
    inc = -(A\scaled);
    dq = P*inc(1:end-1);
    dH = cfg.load_scale_N*inc(end);
    alpha = 1;
    while alpha >= cfg.line_search_min
        test = pisa_residual(cfg,a,d,q+alpha*dq,pattern*(H+alpha*dH));
        if norm(a.S'*test,2)<=(1-1e-4*alpha)*norm(scaled,2), break, end
        alpha = alpha/2;
    end
    if alpha<cfg.line_search_min, error('Line search failed at the prescribed limit.'); end
    q = q+alpha*dq;
    H = H+alpha*dH;
end
error('No equilibrium at the prescribed limit.')
end
