function [e,p2v,cvx_status]=...
    EV_optimization_winter_v2h_fullyear(K,p1baseHPWinter,p1basehpwhWinter,a2,e0,eMax,eMin,tau,ec,dt,pdMax,pcMax,atWork,atHome,...
    n2,Pwinter,pWorkBase,etac,etad,t,tw,th,onRoad,n1,winterPeak,TodaysHeadroom,FutureHeadroom,winterPeakComStock,U_units2bldg,A_attached_bldg,A_detached_home,PdetachedWinter,PattachedWinter,n1d,n1a,cars_attached,cars_detached,ev_start_attached,EnergyCommercial,EnergyResidential,normPrice,...
    EV_to_home,size_detached,size_attached,n_buildings,building_to_home,cars_per_building,frac,A_hv,C_bh,D_bv,scenario,atGrocery,groceryEnergy,atErrands,errandEnergy,multiplier,lambda)

n_detached = n1d;
n_attached = n1a ;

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

% pChemMin(logical(atWork)) = 0;
% pChemMax(logical(atWork)) = 0;
% When EV is on road: no charging/discharging (set limits to zero)
pChemMin(onRoad) = 0;
pChemMax(onRoad) = 0;

pChemMin(logical(atGrocery)) = 0;   
pChemMax(logical(atGrocery)) = 0;   

pChemMin(logical(atErrands)) = 0;   
pChemMax(logical(atErrands)) = 0;  
% Calculate energy consumption while driving
for k=1:K
   w(k,onRoad(k,:)) = ec(onRoad(k,:))/dt;
   
   % grocery run energy
    w(k, atGrocery(k,:)==1) = w(k, atGrocery(k,:)==1) + groceryEnergy(atGrocery(k,:)==1) / dt;

    w(k, atErrands(k,:)==1) = w(k, atErrands(k,:)==1) + errandEnergy(atErrands(k,:)==1) / dt;
end

% --------------------------
% --------------------------
pie = 0.15; % Energy price [$/kWh]
pid = 10;   % Demand charge [$/kW]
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
cvx_begin quiet
cvx_precision low

    variables e(K+1,n2) pChem(K,n2)

expressions homeLoadWinter workLoadWinter %diffCalc;  % just declare holder first

% Total loads
homeLoadWinter = Pwinter...% MEL MFRED
            + sum(p1baseHPWinter,2)... % Heat pump
            + sum(p1basehpwhWinter,2) ...% Heat-pump water heater
            + sum(atHome.*max(etad.*pChem, pChem./etac),2); % EV


workLoadWinter = pWorkBase + sum(atWork .* (pChem ./ etac), 2); % ComStock + EVcharging
%diffCalc=pChem(2:K,:) - pChem(1:K-1,:);

minimize( ...
   DeviationPenalty_EV*sum(max(0, e0 - e(K+1,:))) ...   % EV deviation penalty
 + (1/K   )*dt*EnergyResidential*sum(homeLoadWinter) ...  
    + (1/K)*dt*EnergyCommercial*sum(workLoadWinter) ...                          % Energy usage cost
   + lambda*960*pos(FutureHeadroom*max(homeLoadWinter) - TodaysHeadroom*winterPeak) ...            % Winter peak violation penalty
    + lambda*960*pos(FutureHeadroom*max(workLoadWinter) - TodaysHeadroom*winterPeakComStock) ... 
  + multiplier*(1/(K))*normPrice*norm(diffCalc, 1) ... 
)  


  


    subject to
    % --------------------------
    % Constraints
    % --------------------------
    e(1,:) == e0;
    0.20*eMax <= e <= eMax;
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
      end

   
cvx_end

e=full(e);
pChem=full(pChem);
p2v = max(etad .* pChem, pChem ./ etac) .* atHome ...   % V2H: at home
    + (pChem ./ etac) .* atWork;  
% --------------------------
% Results Processing
% --------------------------
fprintf('CVX optimization completed with status: %s\n', cvx_status);




end