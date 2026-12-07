function [e,p2v,v2hEligible,pChem,homeLoadWinter_s,cvx_status,phatNext]=...
    EV_optimization_winter_v2h_vMpc_sigma(K,p1baseHPWinter,p1basehpwhWinter,a2,e0,eMax,eMin,tau,ec,dt,pdMax,pcMax,atWork,atHome,...
    n2,Pwinter,pWorkBase,etac,etad,t,tw,th,onRoad,n1,winterPeak,TodaysHeadroom,FutureHeadroom,winterPeakComStock,U_units2bldg,A_attached_bldg,A_detached_home,PdetachedWinter,PattachedWinter,n1d,n1a,cars_attached,cars_detached,ev_start_attached,EnergyCommercial,EnergyResidential,normPrice,...
    EV_to_home,size_detached,size_attached,n_buildings,building_to_home,cars_per_building,frac,A_hv,C_bh,D_bv,scenario,atGrocery,groceryEnergy,atErrands,errandEnergy,kMPC,OGpeak_true,MPC_scenarios,lambda)

n_detached = n1d;
n_attached = n1a ;
OGpeak = OGpeak_true;
m = MPC_scenarios;           % number of scenarios
% alpha_load=0.002;
% sigma_t = zeros(K, 1);
% for k = 1:K
%     t = t0 + k - 1;
%     sigma_t(k) = alpha_load* (t - t0); 
% end
t0 = 1;
calibration_window = 24;   % calibrate alpha using first 24 hours only

alpha_load = (0.04)/(calibration_window - 1);   % fixed, based on 24hr, not K

sigma_t = zeros(K,1);
for k = 1:K
    t = t0 + k - 1;
    sigma_t(k) = alpha_load*(t - t0);   % continuous ramp, no reset
end


% --------------------------
% Prepare EV Power Limits
% --------------------------
pChemMin = zeros(K, n2);  % Minimum power (discharge limit)
pChemMax = zeros(K, n2);  % Maximum power (charge limit)
w = zeros(K, n2);         % Energy consumption while driving


valDischarge = pcMax ./ etad;  % Max discharge power _v2
valCharge    = pcMax .* etac;  % Max charge power 


% When EV is at home: allow both charging and discharging
pChemMin = (pChemMin - atHome .* repmat(valDischarge, K, 1));  % Negative = discharge
pChemMax = pChemMax + atHome .* repmat(valCharge, K, 1);     % Positive = charge



% --- split EV indices ---
ev_det_idx = 1:(ev_start_attached-1);        % detached EVs
ev_att_idx = ev_start_attached:n2;           % attached EVs

if scenario == 3
pChemMin(:, ev_att_idx) = 0;
end
%%

% --- Disable V2H for (1 - frac) of EVs ---
    
    mEnable  = round(frac * n2);         % EVs that CAN do V2H
    idxPerm  = randperm(n2);
    idxEnable = idxPerm(1:mEnable);
    v2hEligible = false(1, n2);
    v2hEligible(idxEnable) = true;

    % Set non-eligible EVs to no-discharge
    pChemMin(:, ~v2hEligible) = 0;





%%
% When EV is at work: only charging allowed (no V2H at work)
pChemMax = pChemMax + atWork .* repmat(valCharge, K, 1);


pChemMin(onRoad) = 0;
pChemMax(onRoad) = 0;

pChemMin(logical(atGrocery)) = 0;   
pChemMax(logical(atGrocery)) = 0;   

pChemMin(logical(atErrands)) = 0;   
pChemMax(logical(atErrands)) = 0;  


for k=1:K
   w(k,onRoad(k,:)) = ec(onRoad(k,:))/dt;
   
   % grocery run energy
    w(k, atGrocery(k,:)==1) = w(k, atGrocery(k,:)==1) + groceryEnergy(atGrocery(k,:)==1) / dt;

    w(k, atErrands(k,:)==1) = w(k, atErrands(k,:)==1) + errandEnergy(atErrands(k,:)==1) / dt;
end

% --------------------------
% --------------------------
DeviationPenalty_EV = EnergyResidential / mean(etac); % Penalty for not returning to initial SOC

etad = repmat(etad, K, 1);    
etac = repmat(etac, K, 1);    
eMin = repmat(eMin, K+1, 1);  
eMax = repmat(eMax, K+1, 1);  
a2   = repmat(a2, K, 1);      
tau  = repmat(tau, K, 1);     


% --------------------------
% CVX Optimization 
% --------------------------
fprintf('Setting up CVX optimization for winter...\n');
%%

%%
cvx_begin quiet
cvx_precision low

     variables e(K+1,n2) pChem(K,n2) slackLow(K+1,n2) %homeViol workViol 

expressions homeLoadWinter_s(K,m) workLoadWinter_s(K,m) diffCalc

for s = 1:m
    nonEVload_residential(:,s) = ...
   ( Pwinter ...
   + sum(p1baseHPWinter,2) ...
   + sum(p1basehpwhWinter,2) ) ...
   .* (1 + sigma_t.*randn(K,1)) ;...
 

    homeLoadWinter_s(:,s) = ...
        nonEVload_residential(:,s) ...
        + sum(atHome.*max(etad.*pChem,pChem./etac),2);


    workLoadWinter_s(:,s) = pWorkBase.* (1 + sigma_t.*randn(K,1)) + sum(atWork .* (pChem ./ etac), 2);


end




if K > 1
    diffCalc = pChem(2:K,:) - pChem(1:K-1,:);
    smoothPenalty = (1/(K-1))*normPrice*norm(diffCalc,1);
else
    
    smoothPenalty=0;
end


minimize( ...
  -DeviationPenalty_EV*sum(e(K+1,:)) ...   % EV deviation penalty
  + (1/(m*K)   )*EnergyResidential*sum(sum(homeLoadWinter_s)) ...                          % Energy usage cost
  + (1/(m*K))*EnergyCommercial*sum(sum(workLoadWinter_s)) ...                          % Energy usage cost
  + lambda*960*max(max(0,FutureHeadroom*max(homeLoadWinter_s,[],2) - TodaysHeadroom*OGpeak)) ...homeViol
  + lambda*960*max(max(0,FutureHeadroom*max(workLoadWinter_s,[],2) - TodaysHeadroom*winterPeakComStock))...workViol ...
    + smoothPenalty ... 
   + 1e3*sum(sum(slackLow))...
)  

subject to
% --------------------------
% Constraints
% --------------------------
e(1,:) == e0;
0.2*eMax - slackLow <= e <= eMax ;
slackLow>=0;
e >= 0;
e(2:K+1,:) == a2.*e(1:K,:) + (1-a2).*tau.*(pChem - w);


pChemMin <= pChem <= pChemMax;

    % DETACHED: Per-home demand (K × n_detached)
    homeDemand_detached = PdetachedWinter+ ...
                         p1baseHPWinter(:,1:n_detached) + ...
                         p1basehpwhWinter(:,1:n_detached);
    
    % ATTACHED: Per-building demand (K × n_buildings)
    % Aggregate all unit demands within each building
    homeDemand_attached_units =PattachedWinter+ ...
                                p1baseHPWinter(:,n_detached+1:n1) + ...
                               p1basehpwhWinter(:,n_detached+1:n1);  % K × n1a
    
    HousingUnitsload =[homeDemand_detached,homeDemand_attached_units];


    if scenario == 1
        % ia) building level for attached + detached
        -(D_bv * (atHome .*(pChem .* etad))') <= C_bh * HousingUnitsload';

    elseif scenario == 2
        % ib) per unit for attached, per home for detached — no cross-unit sharing
        -(A_hv * (atHome .*(pChem .* etad))') <= HousingUnitsload';

    elseif scenario == 3
        % ii) pessimistic — V2H only detached, attached cannot discharge
        A_hv_det = A_hv(1:n_detached, :);
        -(A_hv_det * (atHome.*(pChem .* etad))') <= HousingUnitsload(:, 1:n_detached)';
        pChem(:, ev_start_attached:end) >= 0;
    elseif scenario == 4
    % V2G: no home load constraint, all EVs can discharge
    % already handled by pChemMin bounds — just skip constraint
end

cvx_end


e=full(e);
pChem=full(pChem);
p2v = max(etad .* pChem, pChem ./ etac) .* atHome ...   % V2H: at home
    + (pChem ./ etac) .* atWork;                          % charging: at work



phatNext = OGpeak ;
fprintf('CVX optimization completed with status: %s\n', cvx_status);




baseline = Pwinter + sum(p1baseHPWinter,2) + sum(p1basehpwhWinter,2);


MAE  = mean(abs(nonEVload_residential - baseline), 'all');              
MAPE = mean(abs(nonEVload_residential - baseline) ./ baseline, 'all');  

fprintf('MAE  = %.4f \n', MAE);
fprintf('MAPE = %.2f %%\n', MAPE*100);
%pause(.9) %%
end