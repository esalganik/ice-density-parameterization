function R29_seasonal_date_predictor
% R29: does calendar date add predictive skill to the snow-thickness model?
% Save in revision/ and run after R02. Reads R02 predictions and fold
% parameters; no external inputs, optimization toolbox, or refitting of
% existing density branches. Every added coefficient uses training cores
% only. The same 107 Arctic cores and seven campaign folds as R19 are used.
% N-ICE2015 is retained for direct R02/R19 comparison; scores excluding
% its singleton evaluation are also exported (training remains unchanged).
%
% Calendar phase is periodic (fraction of the calendar year, leap years
% accounted for, date at day resolution). Models:
% 1. Original R02 snow + thickness (exact archived fold parameters).
% 2. Add a two-coefficient annual sine/cosine residual correction.
% 3. Add that correction only to the low-snow branch (weight 1-w).
% 4. Calendar date alone: intercept + annual sine/cosine (benchmark).
% 5. Date-assisted snow transition, one bounded coefficient alpha:
%    w_new = w + alpha*(1-w)*coldPrior, 0 <= alpha <= 1.
%    coldPrior = (1+cos(phase-2*pi*45/365))/2 (mid-February maximum,
%    mid-August minimum). A deliberately simple fixed Arctic calendar
%    prior, not a local freeze-up date or an optimized seasonal phase.
% Model 5 preserves both density branches and the fully covered limit.
% Model 2/3 are exploratory additive corrections, not production models.
% Results do not establish that date is universally transferable.

root = fileparts(mfilename('fullpath'));
res = fullfile(root,'results');
fP = fullfile(res,'R02_core_predictions.csv');
fF = fullfile(res,'R02_fold_parameters.csv');
assert(isfile(fP)&&isfile(fF),'Missing R02 CSVs. Save R29 in revision/ and run R02 first.');
opts = detectImportOptions(fP,'TextType','string');
opts = setvartype(opts,{'Date','Model','SnowProduct','CampaignGroup','Dataset','Core','IceAge'},'string');
P = readtable(fP,opts);
F = readtable(fF,'TextType','string');
P = P(P.Model=="Thickness" & P.Eligible==1,:);
F = F(F.Model=="Thickness",:);
products = ["Measured","ERA5","MERRA2"];
modelNames = ["Original","Annual correction","Low-snow annual correction", ...
              "Date only","Date-assisted transition"];
ids = ["Original","Annual","LowSnowAnnual","DateOnly","DateTransition"];
% Fixed descriptive subgroup thresholds, independent of CV fit thresholds.
regimeCut = [.05 .08 .09];
Metrics = table(); Groups = table(); Coeff = table(); Predictions = table();
referenceIDs = [];
for ip = 1:numel(products)
    source = products(ip);
    Q = sortrows(P(P.SnowProduct==source,:),'InputRow');
    B = F(F.SnowProduct==source,:);
    n = height(Q); assert(n>0 && numel(unique(Q.InputRow))==n,'Duplicate/missing core IDs.');
    if ip==1, referenceIDs=Q.InputRow;
    else, assert(isequal(referenceIDs,Q.InputRow),'Snow products have different eligible core sets.'); end
    assert(all(B.Status=="OK"),'R02 contains failed folds.');
    d = datetime(Q.Date,'InputFormat','dd-MMM-yyyy HH:mm:ss','Locale','en_US');
    assert(all(~isnat(d)),'Missing core sampling dates.');
    h=Q.Thickness_m; s=Q.InputSnow_m; y=Q.Observed_kgm3; c=Q.CampaignGroup;
    assert(all(isfinite([h s y Q.Fitted_kgm3 Q.LOCO_kgm3]),'all') && all(h>0 & s>=0));
    yr = year(d); leap = eomday(yr,2)==29;
    phase = 2*pi*(day(d,'dayofyear')-1)./(365+double(leap));
    X = [sin(phase),cos(phase)];
    coldPrior = (1+cos(phase-2*pi*45/365))/2;
    campaigns = unique(c); ng = numel(campaigns);
    assert(ng>1,'At least two campaigns required.');
    fit = nan(n,numel(modelNames)); cv=fit;
    for k=0:ng
        if k==0
            tr=true(n,1); te=tr; label="All"; evaluation="Fit";
            ix=B.Evaluation=="Fit";
        else
            label=campaigns(k); evaluation="LOCO";
            te=c==label; tr=~te;
            ix=B.Evaluation=="LOCO" & B.WithheldGroup==label;
        end
        assert(nnz(ix)==1,'Missing or duplicate R02 fold: %s / %s.',source,label);
        p=B(ix,:);
        assert(p.NTrain==nnz(tr) && p.NTest==nnz(te) && p.NPredicted==nnz(te), ...
            'R02 fold counts differ: %s / %s.',source,label);
        assert(p.P5>0 && p.SnowHigh_m>p.SnowLow_m,'Invalid R02 coefficients.');
        low=p.P1+(p.P2-p.P1).*min(max(h/p.P5,0),1);
        high=p.P6+(911-p.P6).*h/1.1;
        z=h>1.1; high(z)=911-2.5*(h(z)-1.1)/2.4;
        w=min(max((s-p.SnowLow_m)/max(p.SnowHigh_m-p.SnowLow_m,1e-6),0),1);
        base=(1-w).*low+w.*high;
        if k==0, reference=Q.Fitted_kgm3; else, reference=Q.LOCO_kgm3; end
        assert(max(abs(base(te)-reference(te)))<1e-7,'R02 equation mismatch: %s / %s.',source,label);
        % All residual corrections are estimated on training observations
        % evaluated with THIS fold's original model. Never regress on the
        % pooled held-out residuals, which would leak across folds.
        residual=y-base;
        L=X.*(1-w);
        D=[ones(n,1),X];
        assert(rank(X(tr,:))==2 && rank(L(tr,:))==2 && rank(D(tr,:))==3, ...
            'Rank-deficient seasonal design in %s / %s.',source,label);
        b=X(tr,:)\residual(tr);
        bLow=L(tr,:)\residual(tr);
        bDate=D(tr,:)\y(tr);
        v=(1-w).*coldPrior.*(high-low);
        den=sum(v(tr).^2); assert(den>0,'No support for date-transition coefficient.');
        alpha=min(max(sum(v(tr).*residual(tr))/den,0),1);
        pred=[base,base+X*b,base+L*bLow,D*bDate,base+alpha*v];
        if k==0, fit(te,:)=pred(te,:); else, cv(te,:)=pred(te,:); end
        Coeff=[Coeff;table(source,evaluation,label,nnz(tr),nnz(te),b(1),b(2), ...
            bLow(1),bLow(2),bDate(1),bDate(2),bDate(3),alpha, ...
            'VariableNames',{'SnowProduct','Evaluation','WithheldCampaign','NTrain','NTest', ...
            'AnnualSin','AnnualCos','LowSnowSin','LowSnowCos','DateIntercept','DateSin','DateCos','TransitionAlpha'})]; %#ok<AGROW>
    end
    assert(all(isfinite(fit),'all')&&all(isfinite(cv),'all'),'Incomplete predictions.');
    mo=month(d); summer=ismember(mo,6:9); autumn=ismember(mo,[10 11]); winter=ismember(mo,[12 1:5]);
    thin=h<=.8; lowSnow=s<regimeCut(ip);
    groupNames=["Jun-Sep","Oct-Nov","Dec-May","Dec-May thin", ...
        "Dec-May thicker","Dec-May thin low predictor snow","Dec-May local thin low-snow FYI"];
    masks={summer,autumn,winter,winter&thin,winter&~thin,winter&thin&lowSnow, ...
        winter&thin&Q.MeasuredSnow_m<.05&Q.IceAge=="FYI"};
    for j=1:numel(modelNames)
        e=cv(:,j)-y; ef=fit(:,j)-y;
        mseCampaign=nan(ng,1);
        for g=1:ng
            u=c==campaigns(g); mseCampaign(g)=mean(e(u).^2);
            Groups=[Groups;group_row(source,modelNames(j),"Campaign",campaigns(g),u,y,cv(:,j))]; %#ok<AGROW>
        end
        u=c~="N-ICE2015"; if ~any(u),u=true(n,1);end
        Metrics=[Metrics;table(source,modelNames(j),n,ng,rmse_local(ef),rmse_local(e), ...
            sqrt(mean(mseCampaign)),nnz(u),rmse_local(e(u)),mean(e), ...
            rmse_local(e)-rmse_local(cv(:,1)-y), ...
            'VariableNames',{'SnowProduct','Model','N','NCampaigns','FitRMSE','LOCORMSE', ...
            'EqualCampaignRMSE','NExcludingSingleton','LOCORMSE_ExcludingSingleton','LOCOBias','DeltaLOCORMSE'})]; %#ok<AGROW>
        for g=1:numel(masks)
            if any(masks{g}),Groups=[Groups;group_row(source,modelNames(j),"Subset",groupNames(g),masks{g},y,cv(:,j))];end %#ok<AGROW>
        end
    end
    out=Q(:,{'SnowProduct','InputRow','Dataset','CampaignGroup','Core','Date','IceAge','Thickness_m','MeasuredSnow_m','InputSnow_m','Observed_kgm3'});
    for j=1:numel(modelNames)
        out.(char("Fit_"+ids(j)))=fit(:,j);
        out.(char("LOCO_"+ids(j)))=cv(:,j);
    end
    Predictions=[Predictions;out]; %#ok<AGROW>
    fprintf('\n%s: %d cores, %d campaigns, low-snow subgroup cut %.0f cm\n',source,n,ng,100*regimeCut(ip));
    disp(Metrics(Metrics.SnowProduct==source,{'Model','FitRMSE','LOCORMSE','EqualCampaignRMSE','LOCORMSE_ExcludingSingleton'}));
    disp(Groups(Groups.SnowProduct==source & Groups.Grouping=="Subset" & ...
        ismember(Groups.Model,["Original","Annual correction","Date-assisted transition"]),:));
end
outDir=fullfile(res,'R29_seasonal_date_predictor');
if ~isfolder(outDir),mkdir(outDir);end
writetable(Metrics,fullfile(outDir,'R29_metrics.csv'));
writetable(Groups,fullfile(outDir,'R29_campaign_and_subset_metrics.csv'));
writetable(Coeff,fullfile(outDir,'R29_fold_coefficients.csv'));
writetable(Predictions,fullfile(outDir,'R29_predictions.csv'));
fprintf('\nR29 completed. All original branches and results remain unchanged.\n');
fprintf('Fixed-branch augmentation: not a joint refit or a regional validation.\n');
fprintf('Saved tables in %s\n',outDir);
end

function t=group_row(source,model,grouping,name,u,y,p)
e=p(u)-y(u);
t=table(source,model,grouping,name,nnz(u),mean(y(u)),mean(p(u)),mean(e),rmse_local(e), ...
    'VariableNames',{'SnowProduct','Model','Grouping','Group','N','ObservedMean','PredictedMean','Bias','RMSE'});
end
function r=rmse_local(e)
r=sqrt(mean(e.^2));
end
