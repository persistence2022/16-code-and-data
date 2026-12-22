function [summary,T] = compare_conic()
root = fileparts(fileparts(mfilename('fullpath')));
modelDir = fullfile(root,'research_base','research','pisa_model');
restore = path;
guard = onCleanup(@() path(restore));
addpath(modelDir,'-begin');
out = fullfile(root,'outputs','conic');
T = readtable(fullfile(out,'common_grid.csv'),'TextType','string');
assert(height(T)==3936);
x = zeros(height(T),1);
xu = x;
cap = x;
beam = x;
bilinear = nan(height(T),1);
for i = 1:height(T)
    row = T(i,:);
    a = pisa_parameters(row.model,row.z_m,row.D_m,row.L_m,row.Dr_fraction);
    if row.model=="cowden"
        stress = row.Su_Pa;
    else
        stress = row.sigma_Pa;
    end
    D = row.D_m;
    switch row.component
        case "p"
            law = a.p; xs = stress*D/row.G0_Pa; ys = stress*D;
        case "m"
            law = a.m; xs = stress/row.G0_Pa;
            if row.model=="cowden"
                ys = stress*D^2;
            else
                ys = row.p_for_m_N_per_m*D;
            end
        case "H"
            law = a.H; xs = stress*D/row.G0_Pa; ys = stress*D^2;
        case "M"
            law = a.M; xs = stress/row.G0_Pa; ys = stress*D^3;
    end
    x(i) = row.x_SI/xs;
    xu(i) = law.xu;
    cap(i) = law.yu*ys;
    beam(i) = pisa_conic(x(i),law)*ys;
    if row.component=="m"
        assert(law.n==0)
        bilinear(i) = min(law.k*x(i),law.yu)*ys;
    end
end
ok = isfinite(T.reaction_103_SI);
assert(all(isfinite(beam)) && all(isfinite(T.reaction_102_SI)));
assert(all(T.component(~ok)=="m") && all(abs(x(~ok)-xu(~ok))<=1e-5*xu(~ok)));
assert(all(abs(bilinear(~ok)-beam(~ok))<=1e-12*cap(~ok)));
early = x < xu & (xu-x) < 1e-2 & (xu-x) > 1e-5*xu;
e102 = abs(T.reaction_102_SI-beam)./cap;
e103 = abs(T.reaction_103_SI-beam)./cap;
assert(all(abs(T.reaction_102_SI(early)./cap(early)-1)<1e-6));
assert(all(ok(early)));
T.x_normalised = x;
T.endpoint_normalised = xu;
T.capacity_SI = cap;
T.beam_reaction_SI = beam;
T.early_cap_102 = early;
T.finite_103 = ok;
T.difference_102 = e102;
T.difference_103 = e103;
writetable(T,fullfile(out,'reaction_comparison.csv'));
records = struct([]);
for soil = ["cowden","dunkirk"]
    for component = ["p","m","H","M"]
        k = T.model==soil & T.component==component;
        item = struct('model',soil,'component',component,'points',sum(k),...
            'early_cap_102',sum(k & early),'finite_103',sum(k & ok),...
            'max_102',max(e102(k)),'max_103',max(e103(k & ok)),...
            'max_102_outside_early_cap',max(e102(k & ~early)));
        records = [records;item];
    end
end
summary = struct2table(records);
writetable(summary,fullfile(out,'reaction_summary.csv'));
end
