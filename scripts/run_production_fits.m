function run_production_fits(repoRoot,nBootstrap)
% Refit all seven production models from the single integrated D table.
plot_density_map(repoRoot);
R1=analyze_density_model(repoRoot,nBootstrap);
[R2,V2,Q2]=analyze_snow_dependence(repoRoot,nBootstrap);
[R3,V3,Q3]=make_figureS3_snow_dependence_merra(repoRoot,nBootstrap);
[V1,Q1]=make_cross_validation_table(repoRoot);
assert(R2.Coefficients(1)==R3.Coefficients(1) && ...
    R2.Coefficients(3)==R3.Coefficients(3),'Measured-snow fits differ.');
F=[R1;R2;R3([2 4],:)];
V=[V1;V2;V3([2 4],:)];
assert(isequal(F.N,[126;repmat(107,6,1)]),'Unexpected R1 calibration N.');
assert(isequal(V.N,[125;repmat(106,6,1)]),'Unexpected R1 manuscript CV N.');
details=struct('temperature',Q1,'ERA5',{Q2},'MERRA2',{Q3});
res=fullfile(repoRoot,'results');
writetable(F,fullfile(res,'fit_statistics.csv'));
writetable(V,fullfile(res,'campaign_CV_statistics.csv'));
save(fullfile(res,'parameterization_results.mat'),'F','V','details','nBootstrap');
% Same-cohort and CIRFA held-out metrics, from the final A08 workflow.
Q1.Properties.VariableNames={'Campaign','Measured','CV_predicted'};
qList=[{Q1};Q2(:);Q3([2 4])]; qList=qList(:);
campaignCV=table();
for m=1:numel(qList)
    q=qList{m};
    groups=unique(q.Campaign);
    for g=1:numel(groups)
        if groups(g)=="Other" || groups(g)=="", continue; end
        k=q.Campaign==groups(g)&isfinite(q.Measured)&isfinite(q.CV_predicted);
        y=q.Measured(k); e=q.CV_predicted(k)-y; n=numel(y);
        r2=NaN; if n>1 && sum((y-mean(y)).^2)>0, r2=1-sum(e.^2)/sum((y-mean(y)).^2); end
        a=table(F.Formulation(m),groups(g),n,mean(e),sqrt(mean(e.^2)),r2, ...
            'VariableNames',{'Formulation','Campaign','N','Bias','RMSE','R2'});
        campaignCV=[campaignCV;a]; %#ok<AGROW>
    end
end
writetable(campaignCV,fullfile(res,'CV_by_campaign.csv'));
end
