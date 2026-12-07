clear
addpath 'XX'
addpath 'XX'
tic
batteryDeg =   1; % battery degradation with outside temperature is implemented
waterheater = 3;  % set 1 for resitance 2 for heat pump only 3 for hybrid
sizing = 3;       % set 1 for cooling 2 for heating 3 for max of heating or cooling 
waterfile    = 'DHWEventGeneratorOutput.csv';                     % load water scheduler file
rng(1)
stateFolders = { 
'WI', '/Users/priyadarshan/Library/CloudStorage/Box-Box/Herricks/CommStock/weather_data/Wisconsin/';
%'CT', '/Users/priyadarshan/Library/CloudStorage/Box-Box/Herricks/CommStock/weather_data/Connecticut/';
% 'NJ', '/Users/priyadarshan/Library/CloudStorage/Box-Box/Herricks/CommStock/weather_data/New_Jersey/';
  % 'MN', '/Users/priyadarshan/Library/CloudStorage/Box-Box/Herricks/CommStock/weather_data/Minnesota/';
%'FL', '/Users/priyadarshan/Library/CloudStorage/Box-Box/Herricks/CommStock/weather_data/Florida/';
% 'TX', '/Users/priyadarshan/Library/CloudStorage/Box-Box/Herricks/CommStock/weather_data/Texas/';
 %'LA', '/Users/priyadarshan/Library/CloudStorage/Box-Box/Herricks/CommStock/weather_data/Louisiana/';
};
commercial_data_dir_future = '/Users/priyadarshan/Library/CloudStorage/Box-Box/Herricks/CommStock/future_merged_results/';
commercial_data_dir_baseline = '/Users/priyadarshan/Library/CloudStorage/Box-Box/Herricks/CommStock/baseline_merged_results/';

if strcmp(stateFolders{1,1}, 'WI')
    todaysPeakDatabase = 'XX/Wisconsin.xlsx';
    stateID= 54 %32;
elseif strcmp(stateFolders{1,1}, 'CT')
    todaysPeakDatabase = 'XX/Connecticut.xlsx';
    stateID=7 %5;
elseif strcmp(stateFolders{1,1}, 'MN')
    todaysPeakDatabase = 'XX/Minnesota.xlsx';
    stateID=4 %60;
elseif strcmp(stateFolders{1,1}, 'NJ')
    todaysPeakDatabase = 'XX/New Jersey.xlsx';
    stateID=1 %7;
elseif strcmp(stateFolders{1,1}, 'FL')
    todaysPeakDatabase = 'XX/Florida.xlsx';
    stateID=43;
elseif strcmp(stateFolders{1,1}, 'TX')
    todaysPeakDatabase = 'XX/Texas.xlsx';
    stateID=219;
else
   
     todaysPeakDatabase = 'XX/Louisiana';
     stateID=29;
end
todaysPeakData = readtable(todaysPeakDatabase);


for idx = 1:size(stateFolders, 1)
    stateAbbr = stateFolders{idx, 1};
    outputFolder = stateFolders{idx, 2};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%% input data %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 

% timing (hour 0 is noon to make EV simulation easier)
% ti = 0;                      % initial time, h
warmupDays=4;
% nDays = 7+30;  
% tf = (nDays)*24; 
 dt = 1;                      % time step, h
% K = tf/dt;                   % number of time steps
% t = (0:dt:tf)';              % time span, h
n1 = 100          % number of homes (= number of HPs)
L = n1;                      % number of water heater
ft2m2 = 0.092903;
 warmupSteps = warmupDays * 24 / dt;
% Read the CSV file
data = readtable('XX.xlsx');

% Filter cities for state_id = 'AZ'
stateAZ = data(strcmpi(data.state_id, stateAbbr), :);
delta = stateAZ.Delta;

% Extract city names for state_id = 'AZ'
arizonacities = stateAZ.city_ascii;
USAstateName = stateAZ.state_name;
USAcountyNAme = stateAZ.county_name; 
USAstatelat = stateAZ.lat;
USAstatelng = stateAZ.lng;
coolingtemp = stateAZ.x1__CoolingTemp___F_;
heatingtemp = stateAZ.x99__HeatingTemp___F_;


 oneWayCommuteTime = stateAZ.MeanCommutingTime ;


UvalueWall = stateAZ.Uwall;
UvalueWindow = stateAZ.Uwindow;
AttachedHome = stateAZ.AttachedHome_;
DetachedHome = stateAZ.DetachedHome_;
zeroCarinHome = stateAZ.x0Vehicle/100;
oneCarinHome = stateAZ.x1Vehicle/100;
twoCarinHome = stateAZ.x2Vehicle/100;
threeCarinHome = stateAZ.x3_Vehicle/100;
DetachedFloorArea = stateAZ.DetachedFloorArea;
AttachedFloorArea = stateAZ.AttachedFloorArea;

DetachedFloorArea(isnan(DetachedFloorArea))=0;
AttachedFloorArea(isnan(AttachedFloorArea))=0;

DetachedFloorArea(DetachedFloorArea>3000)=3000;
DetachedFloorArea(DetachedFloorArea<1000)=1000;

AttachedFloorArea(AttachedFloorArea>1700)=1700;
AttachedFloorArea(AttachedFloorArea<450)=450;
unitsratio = stateAZ.Units;
CommercialPrice = stateAZ.Commercial;
ResidentialPrice = stateAZ.Residential;

TodaysHeadroom = round(trirnd(1.15,1.36,length(USAcountyNAme),1),2);
FutureHeadroom = 1.2;

houseElecWH = stateAZ.ElectricWH_;

sedans = stateAZ.Cars_;
desiredState = USAstateName(1,1);

PeakRatio_comStock_resStock = stateAZ.PeakRatio;

data = cell(length(arizonacities), 2);

fileName = 'cleanedMFREDdata.xlsx';  

opts = detectImportOptions(fileName);
opts.PreserveVariableNames = 1;
rawData = readtable(fileName,opts);

% % extract and retime aggregate power data
powerTime = rawData{:,1};                                   % time stamp
weatherTime = (datetime(2018,1,1,0,0,0)-warmupDays:hours(dt):datetime(2019,1,1,0,0,0)+warmupDays)';
 
powerTime.Year=2018;


powerTime = powerTime - hours(5);                           % convert UTC to eastern
Power = rawData{:,2:end};                        % individual power profiles
Power = fillmissing(Power, 'linear'); % Or 'constant', 0
individualPower = timetable(powerTime,Power);
individualPower = retime(individualPower,weatherTime);
Datafilling = individualPower{individualPower.powerTime >= datetime(2018,1,1) & ...
                               individualPower.powerTime < datetime(2018,1,1)+warmupDays, :};

Datafilling2019 = individualPower{individualPower.powerTime <= datetime(2019,1,1) & ...
                               individualPower.powerTime > datetime(2019,1,1)-warmupDays, :};

idx2017 = individualPower.powerTime < datetime(2018,1,1);
idx2019 = individualPower.powerTime > datetime(2019,1,1);
individualPower{idx2017,:} = Datafilling;
individualPower{idx2019,:} = Datafilling2019;





individualPower = fillmissing(individualPower,'linear');

hpload_total       = [];
hpwhload_total     = [];
evload_unopt_total = [];
evload_opt_total   = [];
evload_opt_total_work   = [];
MELload_total      = [];
v2hcalc_total      = [];
MELcommercial_total=[];
evload_unopt_total_comm=[];
%for m = 1:12
totalDays = 365;
nDays =totalDays+2*warmupDays            % window size

nBlocks = ceil(totalDays / nDays);
for b=1:nBlocks
            dayStart = (b-1)*nDays + 1;
            %nDays = 7+warmupDays;
            ti = 0;
            tf = (nDays) * 24;       % total hours
            K = tf / dt;         % number of time steps
            t = (0:dt:tf)';        % time vector, hours

%      startDate = datetime(2018, m, 1, 0, 0, 0)- days(warmupDays)
%      endDate = startDate +hours(tf)

     % start and end dates including warmup
    startDate = datetime(2018,1,1) + days(dayStart-1) - days(warmupDays) 
    endDate   = startDate + days(nDays)

        

for stateIdx = stateID %1:length(arizonacities)AZ-15
    cityName = arizonacities{stateIdx}
    stateName = USAstateName{stateIdx};
    countyName = USAcountyNAme{stateIdx}
     if oneWayCommuteTime(stateIdx) < 24
                commuteSpeed = trirnd(15,35,1,1);
            else
                commuteSpeed = trirnd(40,60,1,1);
            end

            commuteDistance = (oneWayCommuteTime(stateIdx))*commuteSpeed/60;

            gamma = 0.65;
            lambda = (delta(stateIdx)+gamma/(1-gamma))/(1+gamma/(1-gamma));

    lat = USAstatelat(stateIdx);
    lng = USAstatelng(stateIdx);
    Uwall = UvalueWall(stateIdx);
    Uwindow = UvalueWindow(stateIdx);
   
    AreaAttached = ft2m2.*AttachedFloorArea(stateIdx);
    AreaDetached = ft2m2.*DetachedFloorArea(stateIdx);

   [RvalueDetached,RvalueAttached,floorAreaDetached,floorAreaAttached] = Rcalc(Uwall,Uwindow,AreaDetached,AreaAttached,n1);


   homeWithElectricWH = houseElecWH(stateIdx);
   percentageSedans = sedans(stateIdx);
   percentageAttached = AttachedHome(stateIdx);
   percentageDetached = DetachedHome(stateIdx);

   n2_0vehicle = zeroCarinHome(stateIdx);
   n2_1vehicle = oneCarinHome(stateIdx);
   n2_2vehicle = twoCarinHome(stateIdx);
   n2_3vehicle = threeCarinHome(stateIdx);

units_per_building = unitsratio(stateIdx);
PeakRatio = PeakRatio_comStock_resStock(stateIdx);
EnergyCommercial = CommercialPrice(stateIdx)/100;
EnergyResidential = ResidentialPrice(stateIdx)/100;

selectedHeadroom = TodaysHeadroom(stateIdx);

houseHPdetached = stateAZ.HP_Detached(stateIdx);
houseAuxdetached = stateAZ.Aux_Detached(stateIdx);

houseHPattached = stateAZ.HP_Attached(stateIdx);
houseAuxattached = stateAZ.Aux_Attached(stateIdx);
housingUnits = stateAZ.HousingUnits(stateIdx);
zone = stateAZ.Zone(stateIdx);
   
   % Replace spaces with underscores in the city name
   countyName = strrep(countyName, ' ','_');
    weatherfileName = fullfile(outputFolder, sprintf('%s_amy2018.csv', countyName));
    %weatherTime = (datetime(2018,1,1,1,0,0):hours(1):datetime(2019,1,1,0,0,0))';
  
    % Check if the file exists before attempting to import weather data
    if exist(weatherfileName, 'file') == 2         
        data{stateIdx,1} =  stateName;
        data{stateIdx, 2} = countyName;
        data{stateIdx, 3} = cityName;
        data{stateIdx, 4} = lat;
        data{stateIdx,5} = lng;
        data{stateIdx, 6} = mean(RvalueDetached);
        data{stateIdx, 7} = mean(RvalueAttached);

    else
        % File doesn't exist, skip processing and move to the next city
        fprintf('File not found for %s\n', cityName);
        continue; % Skip to the next iteration
    end




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%% download weather & basline load data %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Import weather data
[thetaFull, solarFull] = importW(weatherfileName, weatherTime);
%weatherTime = (datetime(2018,1,1,0,0,0):hours(1):datetime(2019,1,1,0,0,0))';
idx2017weather = weatherTime < datetime(2018,1,1,0,0,0);
idx2019weather = weatherTime > datetime(2019,1,1,0,0,0);

% Extract template weather data (first N valid rows)
DatafillingWeather = weatherTime >= datetime(2018,1,1,0,0,0) & ...
              weatherTime <  datetime(2018,1,1,0,0,0)+warmupDays;   % 48 hours (or adjust)


DatafillingWeather2019 = weatherTime <= datetime(2019,1,1,0,0,0) & ...
              weatherTime >  datetime(2019,1,1,0,0,0)-warmupDays;   % 48 hours (or adjust)


thetaTemplate = thetaFull(DatafillingWeather);
solarTemplate = solarFull(DatafillingWeather);

thetaFull(idx2017) = thetaTemplate;
solarFull(idx2017) = solarTemplate;

thetaFull(idx2019) = thetaFull(DatafillingWeather2019);
solarFull(idx2019) = solarFull(DatafillingWeather2019);

 thetaFull=fillmissing(thetaFull,'next') ;
 solarFull=fillmissing(solarFull,'next') ;




data{stateIdx,8}=heatingtemp(stateIdx);
data{stateIdx,9}=coolingtemp(stateIdx);


% Design temperature 
design_temperatureWinter = f2c(heatingtemp(stateIdx)); 
design_temperatureSummer = f2c(coolingtemp(stateIdx)); 




    tStartWinter = startDate ;
    tStartSummer = startDate ;


tEndWinter = tStartWinter + hours(tf); 
tEndSummer = tStartSummer + hours(tf); 

ttWinter = (tStartWinter:hours(dt):tEndWinter)';
thetaWinter = thetaFull(weatherTime>=tStartWinter & weatherTime<tEndWinter);
solarWinter = solarFull(weatherTime>=tStartWinter & weatherTime<tEndWinter);


ttSummer= (tStartSummer:hours(dt):tEndSummer)';
thetaSummer = thetaFull(weatherTime>=tStartSummer & weatherTime<tEndSummer);
solarSummer = solarFull(weatherTime>=tStartSummer & weatherTime<tEndSummer);

%% import 'no electrification' load profile
[Pwinter,fullPwinter,PdetachedWinter,PattachedWinter] = importBaselineElectricity(individualPower,tStartWinter,tEndWinter,weatherTime,n1,desiredState,percentageAttached,percentageDetached);
[Psummer,fullPsummer,PdetachedSummer,PattachedSummer] = importBaselineElectricity(individualPower,tStartSummer,tEndSummer,weatherTime,n1,desiredState,percentageAttached,percentageDetached);

%%
 countyName = strrep(countyName, '_',' ');
 [pWorkFuture] = importCommercialBuildingLoad(commercial_data_dir_future, stateName, countyName,weatherTime);

idx2017work = weatherTime < datetime(2018,1,1,0,0,0);
idx2019work = weatherTime > datetime(2019,1,1,0,0,0);
% Extract template weather data (first N valid rows)
DatafillingWork = weatherTime >= datetime(2018,1,1,0,0,0) & ...
              weatherTime <  datetime(2018,1,1,0,0,0)+warmupDays;   % 48 hours (or adjust)

DatafillingWork2019 = weatherTime <= datetime(2019,1,1,0,0,0) & ...
              weatherTime >  datetime(2019,1,1,0,0,0)-warmupDays;   % 48 hours (or adjust)

loadTemplate = pWorkFuture(DatafillingWork);

pWorkFuture(idx2017work) = loadTemplate;
pWorkFuture(idx2019work) = pWorkFuture(DatafillingWork2019);
pWorkFuture=fillmissing(pWorkFuture,'next') ;

pWorkWinter = pWorkFuture(weatherTime>=tStartWinter & weatherTime<tEndWinter);
pWorkSummer = pWorkFuture(weatherTime>=tStartSummer & weatherTime<tEndSummer);
%%
 [pWorkBase] = importCommercialBuildingLoad(commercial_data_dir_baseline, stateName, countyName, weatherTime);
    

 idx2017workbase = weatherTime < datetime(2018,1,1,0,0,0);
 idx2019workbase = weatherTime > datetime(2019,1,1,0,0,0);

% Extract template weather data (first N valid rows)
DatafillingWorkbase = weatherTime >= datetime(2018,1,1,0,0,0) & ...
              weatherTime <  datetime(2018,1,1,0,0,0)+warmupDays;   % 48 hours (or adjust)

DatafillingWorkbase2019 = weatherTime <= datetime(2019,1,1,0,0,0) & ...
              weatherTime >  datetime(2019,1,1,0,0,0)-warmupDays;   % 48 hours (or adjust)



loadTemplateBase = pWorkBase(DatafillingWorkbase);

pWorkBase(idx2017workbase) = loadTemplateBase;
pWorkBase(idx2019workbase) = pWorkBase(DatafillingWorkbase2019);
pWorkBase=fillmissing(pWorkBase,'next') ;

pWorkBaseWinter = pWorkBase(weatherTime>=tStartWinter & weatherTime<tEndWinter);
pWorkBaseSummer = pWorkBase(weatherTime>=tStartSummer & weatherTime<tEndSummer);


%% Heat pump sizing
      
           designTempCool = coolingtemp(stateIdx); 
           check = 0; 
           [Hp_sizeCooling_detached]=Hp_coolingLoad(thetaFull,solarFull,fullPsummer,n1,mean(RvalueDetached),designTempCool,mean(floorAreaDetached),check);
           check =1; 
           [Hp_sizeCooling_attached]=Hp_coolingLoad(thetaFull,solarFull,fullPsummer,n1,mean(RvalueAttached),designTempCool,mean(floorAreaAttached),check);
           data{stateIdx,10}=Hp_sizeCooling_detached;
           data{stateIdx,11}=Hp_sizeCooling_attached;
   
           designTempHeat = heatingtemp(stateIdx); 
            check = 0; 
           [Hp_sizeHeating_detached]=Hp_heatingLoad(thetaFull,solarFull,fullPwinter,n1,mean(RvalueDetached),designTempHeat,mean(floorAreaDetached),zone,check);
            check = 1;
            [Hp_sizeHeating_attached]=Hp_heatingLoad(thetaFull,solarFull,fullPwinter,n1,mean(RvalueAttached),designTempHeat,mean(floorAreaAttached),zone,check);
           data{stateIdx,12}=Hp_sizeHeating_detached;
           data{stateIdx,13}=Hp_sizeHeating_attached;


       if sizing == 1
           hpSizeAttached = max(Hp_sizeCooling_attached);
           hpSizeDetached = max(Hp_sizeCooling_detached);
           [capLow_Detached_cooling,capHigh_Detached_cooling,capLow_Detached_heating,capHigh_Detached_heating]= select_best_hvac_Cooling(design_temperatureSummer,hpSizeDetached);
           [capLow_Attached_cooling,capHigh_Attached_cooling,capLow_Attached_heating,capHigh_Attached_heating]=select_best_hvac_Cooling(design_temperatureSummer,hpSizeAttached);
       elseif sizing == 2
           hpSizeAttached = max(Hp_sizeHeating_attached);
           hpSizeDetached = max(Hp_sizeHeating_detached);
           [capLow_Detached_cooling,capHigh_Detached_cooling,capLow_Detached_heating,capHigh_Detached_heating] = select_best_hvac_Heating(design_temperatureWinter,hpSizeDetached);
           [capLow_Attached_cooling,capHigh_Attached_cooling,capLow_Attached_heating,capHigh_Attached_heating] = select_best_hvac_Heating(design_temperatureWinter,hpSizeAttached);
       elseif sizing == 3
           if (Hp_sizeHeating_attached>Hp_sizeCooling_attached)
               hpSizeAttached =Hp_sizeHeating_attached;
               [capLow_Attached_cooling,capHigh_Attached_cooling,capLow_Attached_heating,capHigh_Attached_heating] = select_best_hvac_Heating(design_temperatureWinter,hpSizeAttached);
           else
                hpSizeAttached =Hp_sizeCooling_attached;
                [capLow_Attached_cooling,capHigh_Attached_cooling,capLow_Attached_heating,capHigh_Attached_heating]=select_best_hvac_Cooling(design_temperatureSummer,hpSizeAttached);
           end

           if Hp_sizeHeating_detached>Hp_sizeCooling_detached
               hpSizeDetached = Hp_sizeHeating_detached;
               [capLow_Detached_cooling,capHigh_Detached_cooling,capLow_Detached_heating,capHigh_Detached_heating] = select_best_hvac_Heating(design_temperatureWinter,hpSizeDetached);
           else
               hpSizeDetached = Hp_sizeCooling_detached;
               [capLow_Detached_cooling,capHigh_Detached_cooling,capLow_Detached_heating,capHigh_Detached_heating]= select_best_hvac_Cooling(design_temperatureSummer,hpSizeDetached);
           end
       end





%% generate building and hp parameters
    [a1_detached,C_detached,R_detached,eta1_detached,Tset_detached,qeSummer_detached,pMax1_detached,pMaxAux_detached] = generateBuildingModelsSummer(n1,dt,K,thetaSummer,t,Psummer,solarSummer,RvalueDetached,hpSizeDetached,floorAreaDetached);
    [eta2_detached,qeWinter_detached] = generateBuildingModelsWinter(zone,n1,K,thetaWinter,Pwinter,solarWinter,floorAreaDetached);


    [a1_attached,C_attached,R_attached,eta1_attached,Tset_attached,qeSummer_attached,pMax1_attached,pMaxAux_attached] = generateBuildingModelsSummer(n1,dt,K,thetaSummer,t,Psummer,solarSummer,RvalueAttached,hpSizeAttached,floorAreaAttached);
    [eta2_attached,qeWinter_attached] = generateBuildingModelsWinter(zone,n1,K,thetaWinter,Pwinter,solarWinter,floorAreaAttached);


%% generate water heater parameters
[Rw,aw,wwWinter,thetaw,Tsetw,etaw,pMaxHPWH,pMaxR] = generateWaterHeaterModelsWinter(waterfile,L,dt,tStartWinter,tEndWinter,warmupDays,weatherTime);
[wwSummer] = generateWaterHeaterModelsSummer(waterfile,L,dt,tStartSummer,tEndSummer,warmupDays,weatherTime);


%% electric vehicle parameters


 n2 =1*round(n1*n2_1vehicle) + 2*round(n1*n2_2vehicle) + 3*(n1-round(n1*n2_0vehicle)-round(n1*n2_1vehicle)-round(n1*n2_2vehicle));

     [a2,etac,etad,eMinWinter,eMaxWinter,pcMax,pdMax,tau,e0Winter,p0,ecWinter,atHome,atWork,onRoad,tw,th,commuteDistanceProfile,sedan_idx,pickup_idx,alphaWinter,atGrocery,groceryEnergyWinter,atErrands,errandEnergyWinter] = generateEVmodelsWinter(n2,nDays,K,thetaWinter,batteryDeg,dt,t,commuteDistance,percentageSedans,design_temperatureWinter,design_temperatureSummer,warmupDays);
    [ecSummer,eMinSummer,eMaxSummer,e0Summer,alphaSummer,groceryEnergySummer,errandEnergySummer]  = generateEVmodelsSummer(n2,nDays,K,thetaSummer,batteryDeg,dt,t,percentageSedans,commuteDistanceProfile,sedan_idx,pickup_idx);

eMax = max(eMaxWinter,eMaxSummer);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%% baseline simulation %%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
n1a= round(n1*percentageAttached);
n1d=n1-round(n1*percentageAttached);
ntot=n1a+n1d;

eta1=[];
eta2=[];
pMax1=[];
Tset=[];
a1=[];
R=[];
qeWinter=[];
qeSummer=[];
pMaxAux=[];
cap2Winter=[];
cap2Summer=[];


eta1(:,1:n1d)=eta1_detached(:,1:n1d);
eta1(:, n1d+1:n1d+n1a)=eta1_attached(:,1:n1a);
eta2(:,1:n1d)=eta2_detached(:,1:n1d);
eta2(:, n1d+1:n1d+n1a)=eta2_attached(:,1:n1a);
pMax1(:,1:n1d)=pMax1_detached(:,1:n1d);
pMax1(:, n1d+1:n1d+n1a)=pMax1_attached(:,1:n1a);
Tset(:,1:n1d)=Tset_detached(:,1:n1d);
Tset(:, n1d+1:n1d+n1a)=Tset_attached(:,1:n1a);
a1(:,1:n1d)=a1_detached(:,1:n1d);
a1(:, n1d+1:n1d+n1a)=a1_attached(:,1:n1a);
R(:,1:n1d)=R_detached(:,1:n1d);
R(:, n1d+1:n1d+n1a)=R_attached(:,1:n1a);
qeWinter(:,1:n1d)=qeWinter_detached(:,1:n1d);
qeWinter(:, n1d+1:n1d+n1a)=qeWinter_attached(:,1:n1a)./4;
qeSummer(:,1:n1d)=qeSummer_detached(:,1:n1d);
qeSummer(:, n1d+1:n1d+n1a)=qeSummer_attached(:,1:n1a)./4;
pMaxAux(:,1:n1d)=pMaxAux_detached(:,1:n1d);
pMaxAux(:, n1d+1:n1d+n1a)=pMaxAux_attached(:,1:n1a);

floorArea = zeros(1,n1);
floorArea(:,1:n1d)=floorAreaDetached(1:n1d,1);
floorArea(:, n1d+1:n1d+n1a)=floorAreaAttached(1:n1a,1);


thetaHigh = f2c(47);
thetaLow = f2c(5);
capHigh = capHigh_Detached_heating;
capLow = capLow_Detached_heating; 
cap = @(x) capLow + (capHigh - capLow)/(thetaHigh - thetaLow)*(x - thetaLow);
cap2_detached_winter = repmat(cap(thetaWinter),1,n1d);

capHigh = capHigh_Attached_heating;
capLow = capLow_Attached_heating; 
cap = @(x) capLow + (capHigh - capLow)/(thetaHigh - thetaLow)*(x - thetaLow);
cap2_attached_winter = repmat(cap(thetaWinter),1,n1a);

cap2Winter(:,1:n1d)=cap2_detached_winter(:,1:n1d);
cap2Winter(:, n1d+1:n1d+n1a)=cap2_attached_winter(:,1:n1a);


capHigh = capHigh_Detached_cooling ;
capLow = capLow_Detached_cooling ;
thetaHigh = f2c(95);
thetaLow = f2c(82);
cap = @(x) capHigh - (capHigh - capLow)/(thetaHigh - thetaLow)*(x - thetaLow);
cap2=cap(thetaSummer);
cap2_detached_summer = repmat(cap(thetaSummer),1,n1d);
cap2_detached_summer_all = repmat(cap(thetaSummer),1,n1);

capHigh =capHigh_Attached_cooling ;
capLow = capLow_Attached_cooling;
cap = @(x) capHigh - (capHigh - capLow)/(thetaHigh - thetaLow)*(x - thetaLow);
cap2_attached_summer = repmat(cap(thetaSummer),1,n1a);
cap2_attached_summer_all = repmat(cap(thetaSummer),1,n1);

cap2Summer(:,1:n1d)=cap2_detached_summer(:,1:n1d);
cap2Summer(:, n1d+1:n1d+n1a)=cap2_attached_summer(:,1:n1a);

%% heat pumps

 [p1baseSummer,HPloadSummer,TbaseSummer] = heatPumpSimulationSummer(K,n1,cap2Summer,eta1,pMaxAux,Tset,a1,R,qeSummer,thetaSummer);
 [p1baseWinter,HPloadWinter,TbaseWinter,p_hp_Cap,auxCap] = heatPumpSimulationWinter(K,n1,cap2Winter,eta2,pMaxAux,Tset,a1,R,qeWinter,thetaWinter);
 

 %% Perform EV simulation for summer and winter
[phBaseSummer,pwBaseSummer,eBaseSummer,pdBaseSummer] = evSimulationSummer(K,n2,e0Summer,p0,eMinSummer,eMax,pcMax,a2,tau,etac,etad,dt,ecSummer,onRoad,atHome,atWork,atGrocery,groceryEnergySummer,atErrands,errandEnergySummer);
[phBaseWinter,pwBaseWinter,eBaseWinter,pdBaseWinter] = evSimulationWinter(K,n2,e0Winter,p0,eMinWinter,eMax,pcMax,a2,tau,etac,etad,dt,ecWinter,onRoad,atHome,atWork,atGrocery,groceryEnergyWinter,atErrands,errandEnergyWinter);

%% heat-pump water heaters
[p1basehpwhSummer,HPWHloadSummer,TbasewSummer,TsetwSummer] = heatPumpWaterHeaterSimulationSummer(K,L,pMaxHPWH,etaw,pMaxR,aw,Rw,wwSummer,thetaw,waterheater);
[p1basehpwhWinter,HPWHloadWinter,TbasewWinter,TsetwWinter] = heatPumpWaterHeaterSimulationWinter(K,L,pMaxHPWH,etaw,pMaxR,aw,Rw,wwWinter,thetaw,waterheater);


%% winter peak
check =0;
[electricPower_detachedWinter,waterHeatingLoadWinter]=winterPeakcalc(zone,thetaWinter(warmupSteps+1:end,:),solarWinter(warmupSteps+1:end,:),dt,Pwinter(warmupSteps+1:end,:),n1,weatherTime,R_detached,cap2_detached_winter(warmupSteps+1:end,:),HPWHloadWinter(warmupSteps+1:end,:),houseHPdetached,p1basehpwhWinter(warmupSteps+1:end,:),floorAreaDetached,pMaxAux_detached(warmupSteps+1:end,:),houseAuxdetached,homeWithElectricWH,percentageDetached,check);
check =1;
[electricPower_attachedWinter,~]=winterPeakcalc(zone,thetaWinter(warmupSteps+1:end,:),solarWinter(warmupSteps+1:end,:),dt,Pwinter(warmupSteps+1:end,:),n1,weatherTime,R_attached,cap2_attached_winter(warmupSteps+1:end,:),HPWHloadWinter(warmupSteps+1:end,:),houseHPattached,p1basehpwhWinter(warmupSteps+1:end,:),floorAreaAttached,pMaxAux_attached(warmupSteps+1:end,:),houseAuxattached,homeWithElectricWH,percentageAttached,check);

winterPeak =  quantile(  sum(waterHeatingLoadWinter,2) + Pwinter(warmupSteps+1:end,:) + electricPower_detachedWinter + electricPower_attachedWinter,0.99);


%% summer peak
    check=0;
    [electricPower_detached,~,waterHeatingLoad_detached]=summerPeakcalc(thetaSummer(warmupSteps+1:end,:),solarSummer(warmupSteps+1:end,:),dt,Psummer(warmupSteps+1:end,:),n1,weatherTime,R_attached,cap2_detached_summer_all(warmupSteps+1:end,:),HPWHloadSummer(warmupSteps+1:end,:),homeWithElectricWH,p1basehpwhSummer(warmupSteps+1:end,:),floorAreaDetached,check);
    check=1;
    [electricPower_attached,~,~]=summerPeakcalc(thetaSummer(warmupSteps+1:end,:),solarSummer(warmupSteps+1:end,:),dt,Psummer(warmupSteps+1:end,:),n1,weatherTime,R_detached,cap2_attached_summer_all(warmupSteps+1:end,:),HPWHloadSummer(warmupSteps+1:end,:),homeWithElectricWH,p1basehpwhSummer(warmupSteps+1:end,:),floorAreaAttached,check);
      
 summerPeak = quantile(  sum(waterHeatingLoad_detached,2) + Psummer(warmupSteps+1:end,:) + sum(electricPower_attached(:,1:round(n1*percentageAttached)),2) + sum(electricPower_detached(:,1:n1-round(n1*percentageAttached)),2),0.99);
    


if max(summerPeak,winterPeak)<1e3
    s = 1; % unit scalar, divide by s to convert from kW to plot units
    else
    s = 1e3; % for MW
end
%%
resModelPeakWinter = quantile(Pwinter + HPWHloadWinter  + HPloadWinter,0.99); % kW (your model's residential peak)
resModelPeakSummer = quantile(Psummer + HPWHloadSummer  + HPloadSummer,0.99);

comStockPeakBaseline = 0.9 ;%PWh
EIApeakBaseline = 1.390; %PWh
comStockCalibration = EIApeakBaseline / comStockPeakBaseline; % = 1.544

pWorkBaseWinter_kW= pWorkBaseWinter*4;% kWh/15min -> kW
pWorkBaseSummer_kW= pWorkBaseSummer*4;% kWh/15min -> kW
pWorkWinter_kW= pWorkWinter*4;% kWh/15min -> kW
pWorkSummer_kW= pWorkSummer*4;% kWh/15min -> kW

% ComStock baseline peak 
Corrected_comStockPeakWinter_baseline_load = (comStockCalibration*pWorkBaseWinter_kW(:)); % 
Corrected_comStockPeakSummer_baseline_load = (comStockCalibration*pWorkBaseSummer_kW(:)); %

Corrected_comStockPeakWinter_baseline_peak = max(comStockCalibration*pWorkBaseWinter_kW(:)); 
Corrected_comStockPeakSummer_baseline_peak = max(comStockCalibration*pWorkBaseSummer_kW(:));

% ComStock future peak 
Corrected_pWorkWinter_future_load = (comStockCalibration*pWorkWinter_kW(:)); %
Corrected_pWorkSummer_future_load = (comStockCalibration*pWorkSummer_kW(:)); %

Corrected_pWorkWinter_future_peak = max(comStockCalibration*pWorkWinter_kW(:)); 
Corrected_pWorkSummer_future_peak = max(comStockCalibration*pWorkSummer_kW(:)); 

%Edgie commercial peak
comEdgiePeakWinter_future = resModelPeakWinter * PeakRatio*comStockCalibration; % (PeakRatio = ComStock/ResStock)
comEdgiePeakSummer_future = resModelPeakSummer * PeakRatio*comStockCalibration; %

comEdgiePeakWinter_baseline = winterPeak * PeakRatio*comStockCalibration; %
comEdgiePeakSummer_baseline = summerPeak * PeakRatio*comStockCalibration; %

% Apply scaling
pWorkWinter_future =  Corrected_pWorkWinter_future_load*comEdgiePeakWinter_future/Corrected_pWorkWinter_future_peak;
pWorkSummer_future =  Corrected_pWorkSummer_future_load*comEdgiePeakSummer_future/Corrected_pWorkSummer_future_peak;
pWorkWinter_todays =  Corrected_comStockPeakWinter_baseline_load*comEdgiePeakWinter_baseline/Corrected_comStockPeakWinter_baseline_peak;
pWorkSummer_todays =  Corrected_comStockPeakSummer_baseline_load*comEdgiePeakSummer_baseline/Corrected_comStockPeakSummer_baseline_peak;
 %%

 winterPeakComStock_todays = quantile(pWorkWinter_todays(warmupSteps+1:end,:),0.99);

 summerPeakComStock_todays = quantile(pWorkSummer_todays(warmupSteps+1:end,:),0.99);





data{stateIdx, 14}=max(summerPeak/s,winterPeak/s);
todaysPeakresidential =(n1/100)* max([todaysPeakData{stateIdx,14}, todaysPeakData{stateIdx,30}, todaysPeakData{stateIdx,33}] * s);


data{stateIdx,24}= max(winterPeakComStock_todays/s,summerPeakComStock_todays/s);
peaktodayscommercial = (n1/100)*max([todaysPeakData{stateIdx,24},todaysPeakData{stateIdx,36}*s,todaysPeakData{stateIdx,37}*s]);
%%


[U_units2bldg,A_attached_bldg,A_detached_home,cars_attached,cars_detached,ev_start_attached,EV_to_home,size_detached,size_attached,n_buildings,building_to_home,cars_per_building,A_hv,C_bh,D_bv] = EV_Allocation_v2(units_per_building,n1,n2,n1a,n1d,floorArea,ft2m2);

%%

P1baseHP = max(p1baseSummer,p1baseWinter);
P1baseHPWH = max(p1basehpwhSummer,p1basehpwhWinter);
ec = max(ecSummer,ecWinter);
e0 = max(e0Summer,e0Winter);
groceryEnergy = max(groceryEnergyWinter,groceryEnergySummer);
errandEnergy = max(errandEnergyWinter,errandEnergySummer);
eMin = min(eMinSummer,eMinWinter);
P_fullyear =max(Psummer,Pwinter);
P_work = max(pWorkSummer_future,pWorkWinter_future);
Pdetached=max(PdetachedSummer,PdetachedWinter);
Pattached=max(PattachedSummer,PattachedWinter);

P_ev_Residentialfullyear = max(phBaseSummer,phBaseWinter);
P_ev_Commercialfullyear = max(pwBaseSummer,pwBaseWinter);

if warmupDays > 0
            % Calculate number of time steps in warm-up period
            warmupSteps = warmupDays * 24 / dt;

            % Trim all results to remove warm-up period
            P1baseHP=P1baseHP(warmupSteps+1:end-warmupSteps,:);
            P1baseHPWH=P1baseHPWH(warmupSteps+1:end-warmupSteps,:);
            P_fullyear = P_fullyear(warmupSteps+1:end-warmupSteps,:);
            P_ev_Residentialfullyear = P_ev_Residentialfullyear(warmupSteps+1:end-warmupSteps,:);
            P_ev_Commercialfullyear = P_ev_Commercialfullyear(warmupSteps+1:end-warmupSteps,:);
            Pattached=Pattached(warmupSteps+1:end-warmupSteps,:);
            Pdetached=Pdetached(warmupSteps+1:end-warmupSteps,:);
           % phWinter=phWinter(warmupSteps+1:end-warmupSteps,:);

            atWorkm=atWork(warmupSteps+1:end-warmupSteps,:);
            atHomem=atHome(warmupSteps+1:end-warmupSteps,:);
            onRoadm=onRoad(warmupSteps+1:end-warmupSteps,:);

            atGrocerym=atGrocery(warmupSteps+1:end-warmupSteps,:);
            atErrandsm=atErrands(warmupSteps+1:end-warmupSteps,:);
            e0Winter= eBaseWinter(warmupSteps,:);
            HPWHloadWinter=sum(P1baseHPWH,2)/s;
            P_work = P_work(warmupSteps+1:end-warmupSteps,:);
            HPloadWinter=sum(P1baseHP,2)/s;

            Km=length(P1baseHP);
 end



idx = e0 < eMin;
e0(idx) = eMin(idx) ./ etad(idx);
%%
frac=1;
scenario=1;
normPrice=1.5e5;
multiplier=100;
[eWinter,phWinter,cvx_statusW]=EV_optimization_winter_v2h_fullyear(Km,P1baseHP,P1baseHPWH,a2,e0,eMax,eMin,tau,ec,dt,pdMax,pcMax,atWorkm,atHomem,...
 n2,P_fullyear,P_work,etac,etad,t,tw,th,onRoadm,n1,todaysPeakresidential,FutureHeadroom,1,peaktodayscommercial,U_units2bldg,A_attached_bldg,A_detached_home,Pdetached,Pattached,n1d,n1a,cars_attached,cars_detached,ev_start_attached,...
 EnergyCommercial,EnergyResidential,normPrice,EV_to_home,size_detached,size_attached,n_buildings,building_to_home,cars_per_building,frac,A_hv,C_bh,D_bv,scenario,atGrocerym,groceryEnergy,atErrandsm,errandEnergy,multiplier,lambda);


data{stateIdx, 15}=quantile(P_fullyear/s + HPWHloadWinter/s + sum(P_ev_Residentialfullyear,2)/s + HPloadWinter/s,0.99);
LoadOptimizedWinter = P_fullyear/s + HPWHloadWinter/s + sum(atHomem.*phWinter,2)/s + HPloadWinter/s;

data{stateIdx,30} = quantile(LoadOptimizedWinter,0.99);
data{stateIdx,31} =  (data{stateIdx, 15}-data{stateIdx,30})*100/data{stateIdx, 15};



fprintf('n1: %f, Reduction %f \n',n1,(data{stateIdx, 15}-data{stateIdx,30})*100/data{stateIdx, 15});



phWinter( phWinter <= 1e-3 & phWinter >= -1e-3)=0;
product = atHomem .* phWinter;
data{stateIdx,32} = sum(sum(product < 0, 1),2);% v2h

%----------------------------------------------------------------------
    % Assign monthly load variables
    %----------------------------------------------------------------------
    hpload       = P1baseHP;
    hpwhload     = P1baseHPWH;
    evload_unopt = P_ev_Residentialfullyear;
    evload_unoptComm = P_ev_Commercialfullyear;
    evload_opt   = atHomem.* phWinter;
    evload_opt_work = atWorkm.* phWinter;
    MELload      = P_fullyear;
    v2hcalc      = product;
    MELcommercial = P_work    ; 
    %----------------------------------------------------------------------
    % Append each month's data to the annual total
    %----------------------------------------------------------------------
    hpload_total       = [hpload_total; hpload];
    hpwhload_total     = [hpwhload_total; hpwhload];
    evload_unopt_total = [evload_unopt_total; evload_unopt];
    evload_unopt_total_comm = [evload_unopt_total_comm; evload_unoptComm];
    evload_opt_total   = [evload_opt_total; evload_opt];
    evload_opt_total_work   = [evload_opt_total_work; evload_opt_work];
    MELload_total      = [MELload_total; MELload];
    v2hcalc_total      = [v2hcalc_total;v2hcalc];
   MELcommercial_total =[MELcommercial_total;MELcommercial];

%%
   nHours = length(MELload_total);
timeVec = datetime(2018,1,1,0,0,0) + hours(0:nHours-1);  % adjust year if needed
dayNum = day(timeVec,'dayofyear');   % returns 1…365
% --- Compute total loads ---
unopt_total = MELload_total + sum(hpwhload_total,2) + sum(hpload_total,2) + sum(evload_unopt_total,2);
opt_total   = MELload_total + sum(hpwhload_total,2) + sum(hpload_total,2) + sum(evload_opt_total,2);

unopt_work = sum(MELcommercial_total,2) + sum(evload_unopt_total_comm,2);
opt_work = sum(MELcommercial_total,2) + sum(evload_opt_total_work,2);

% --- Plot ---

% Month setup (30 days per month)
monthDays  = 30;
monthTicks = 1:monthDays:360;
monthLabels = {'Jan','Feb','Mar','Apr','May','Jun', ...
               'Jul','Aug','Sep','Oct','Nov','Dec'};

figure;

subplot(3,1,1)
plot(dayNum, unopt_total, 'LineWidth', 1.2); hold on
plot(dayNum, opt_total, 'LineWidth', 1.2);
yline(FutureHeadroom*todaysPeakresidential/s, '--r', 'LineWidth', 1.2);
ylabel('Residential Load (kW)');
xlim([1 365]);
set(gca,'XTick',monthTicks,'XTickLabel',monthLabels);

xlabel('Day of Year');
legend('Without V2H','With V2H','Optimized Peak','Location','northeast');
grid on;



rowsPerDay = 24;
numDays = size(v2hcalc_total, 1) / rowsPerDay;
numVehicles = size(v2hcalc_total, 2);
dischargeEvents = zeros(numDays, numVehicles);  % Rows: days, Columns: EVs
for day = 1:numDays
dayRows = (day-1)*rowsPerDay + 1 : day*rowsPerDay;
dayData = v2hcalc_total(dayRows, :);  % 24x100 for that day
for ev = 1:numVehicles
evData = dayData(:, ev);               % 24×1 vector for EV that day
isDischarging = evData < 0;            % logical vector
transitions = diff([0; isDischarging]) == 1;  % find start of each discharge block
dischargeEvents(day, ev) = sum(transitions);  % count how many blocks
end
end
% Optional: total events per day across all EVs
totalEventsPerDay = sum(dischargeEvents, 2);


% Sum over rows (days) to get total events per EV
totalEventsPerEV = sum(dischargeEvents, 1);  % 1×numVehicles
% Find EV indices with at least one discharge
evIndices = find(totalEventsPerEV > 0);
% Print EV index and number of discharges
fprintf('EV Index\tTotal Discharge Events\n');
for i = 1:length(evIndices)
idx = evIndices(i);
fprintf('%d\t\t%d\n', idx, totalEventsPerEV(idx));
end




dailyDischargePower = zeros(numDays, 1);
for day = 1:numDays
    dayRows = (day-1)*rowsPerDay + 1 : day*rowsPerDay;
    dayData = v2hcalc_total(dayRows, :);  % 24xN
    dischargeOnly = dayData(dayData < 0);  % extract only discharge values
    dailyDischargePower(day) = -sum(dischargeOnly);  % make it positive for plotting
end




subplot(3,1,2);
bar(1:numDays, totalEventsPerDay);
xlabel('Month');
ylabel('Discharge Events');
title('Total V2H Discharge Events per Day (All EVs)');
grid on
grid minor
set(gca,'XTick',monthTicks,'XTickLabel',monthLabels);


subplot(3,1,3);
bar(evIndices, totalEventsPerEV(evIndices));
xlabel('EV \#');
ylabel('Discharge Events');
title('Total V2H Discharge Events per EV');

% Add the calculated text
xLimits = xlim;
yLimits = ylim;
% text(xLimits(1) + 0.05 * range(xLimits), yLimits(2) - 0.1 * range(yLimits), percentText, ...
%     'FontSize', 24, 'Color', 'k');

grid on
grid minor

figure()
subplot(1,2,1)
v2hdays=dischargeEvents>0;
histogram(sum(v2hdays))
grid on
grid minor
ylabel("\# EV")
xlabel("\# V2H days per year")

dischargeHours = sum(v2hcalc_total< 0, 1);   % 1 x 162, hours per EV
subplot(1,2,2)
histogram(dischargeHours)
grid on
grid minor
ylabel('\# EV')
xlabel('\# hours discharge per year')


toc
end

fprintf('State: %s, County: %s City: %s, \n', stateName, countyName, cityName);

toc
end





toc

soc1 = eBaseWinter(warmupSteps+1:end-warmupSteps,:) ./ eMax;
soc2 = eWinter     ./ eMax;
dt = 3600;                 % time step in seconds
nT = size(soc2,1);          % number of rows (time steps)
time = (0:nT-1)' * dt;     % time vector [s], starts at 0
unopt_out = [time, soc1];
opt_out   = [time, soc2];

writematrix(opt_out, 'optimized.csv');
writematrix(unopt_out, 'base.csv');




end


