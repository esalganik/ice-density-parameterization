function p_opt = fit_measured_snow_zero(cost_fun,p0,opts,rho_low_const_bounds, ...
    hi0_low_bounds,rho_thick_0_bounds,hs_high_min,hs_high_max,fastBootstrap)
% Final A08 optimizer, shared by production figures and R02.
% Exactly 30 deterministic random starts plus four fixed starts; two for bootstrap.
if nargin<9, fastBootstrap=false; end
% Fixed-zero lower measured-snow threshold; all other original bounds.
lb=[830 rho_low_const_bounds(1) 0 hs_high_min hi0_low_bounds(1) rho_thick_0_bounds(1)];
ub=[900 rho_low_const_bounds(2) 0 hs_high_max hi0_low_bounds(2) rho_thick_0_bounds(2)];
clip=@(p) min(max(p(:).',lb),ub);
expand=@(q) [q(1:2),0,q(3:5)];
% Fixed starts are generic numerical anchors, not full-data fitted coefficients.
mid=(lb+ub)/2;
anchor1=mid; anchor1(4)=lb(4);
anchor2=anchor1; anchor2(1)=860; anchor2(5)=2; anchor2(6)=907;

if fastBootstrap
    % First start: full-sample fit; second: original generic start.
    starts=[p0(:).';857 908 0 0.07 1.9 905];
else
    stream=RandStream('mt19937ar','Seed',1);
    starts=[p0(:).';mid;anchor1;anchor2;lb+rand(stream,30,6).*(ub-lb)];
end
p_opt=clip(p0); bestCost=cost_fun(p_opt);
nConverged=0;
for k=1:size(starts,1)
    s=clip(starts(k,:));
    sCost=cost_fun(s);
    if isfinite(sCost) && sCost<bestCost, p_opt=s; bestCost=sCost; end
    [q,~,flag]=fminsearch(@(q)cost_fun(expand(q)),s([1 2 4 5 6]),opts);
    nConverged=nConverged+(flag>0);
    candidate=clip(expand(q));
    c=cost_fun(candidate);
    if all(isfinite(candidate)) && isfinite(c) && c<bestCost
        p_opt=candidate; bestCost=c;
    end
end
assert(isfinite(bestCost)&&p_opt(3)==0,'No valid fixed-zero fit.');
if nConverged==0, warning('No multistart solver reported convergence.'); end
end
