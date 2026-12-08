%
% main_rain2sm_12hr: fill the gaps contained in SMAP L3 9 km product based
%                    on the simplified water balance equation - this code
%                    is a reduced version of the method applied in our WRR 
%                    2023 paper (https://doi.org/10.1029/2023WR034457) by
%                    removing the incorporation of all the losses within a
%                    SMAP 36 km pixel in building soil moisture-based loss 
%                    function if the amount of valid dry-down segments in a
%                    9 km pixel is lower than a threshold.
%
%
% inputs: gpm_pp:  GPM 12-hourly precipitation in mm/day (time series * pixel)
%         smap_sm: SMAP 9 km soil moisture in m3/m3      (time series * pixel)
%         phi:     soil porosity (m3/m3) in the given pixel (pixel * 1) 
%         
%
% outputs: figure 1: illustration of SMAP dry-down extraction and their
%                    loss regression.
%
%          figure 2: time series of SMAP filled-in soil moisture
%
%          output_data1: a data array with 6 columns: utc-time, SMAP soil
%          moisture, estimated loss, SMAP gap-filled soil moisture, quality
%          flag
%
%          output_data2: a data array with 7 columns: dry-down order,
%          initial dry-down soil moisture, observed loss, time difference
%          between dry-down soil moisture, lowess loss, quantile loss
%
%          output_data3: a list of key parameters:
%          p1,p2,phi0,phip,Z(qlos),alpha (qlos), and beta
%          (qlos),Z(llos),alpha(llos)
%
%
%  
%   Runze Zhang, 08/2024
%
%

clear; clc; close all;
warning('off');

%% A1. Preparation 

% folders relative to this script (repository root)
root_folder   = fileparts(mfilename('fullpath'));
input_folder  = fullfile(root_folder,'inputs');
output_folder = fullfile(root_folder,'outputs');
if ~exist(output_folder,'dir'); mkdir(output_folder); end

% target pixel (column of smap_sm/gpm_pp, 1 to 100 in the example data).
% Pixel 82 reproduces the reference outputs in 'reference/'. Set to [] to
% pick a random pixel as in the original script.
pixel_id = 82;

% data loading
load(fullfile(input_folder,'e1_gpm_pp_9km.mat'));   % gpm_pp: mm/day
load(fullfile(input_folder,'e1_smap_sm_9km.mat'));  % smap_sm:m3/m3
load(fullfile(input_folder,'e1_porosity_9km.mat')); % phi: m3/m3

% dry-down setting
consec  = 3;                 % threshold of the minimum number of SMAP consecutive observations considered for dry-down segments
ppmin   = 0;                 % threshold of precipitation minimum rate - precipitation below this threshold is assumed to be 0.
hourdif = 48;                % threshold of the maximum time difference (in hours) between SMAP consecutive observations

% gap-filling setting
deltaT = 0.5;                % targeted time interval in days, e.g., 1 = 1 day
hourgap = 24 * deltaT;       % unit gaps between two gap-filled data in hours

% start and end dates of the input datasets
t1 = datetime(2015,04,01,00,00,00);
t2 = datetime(2021,03,31,12,00,00);

tt = (t1:hours(hourgap):t2).';

tt_datenum = datenum(tt);

% options of initial beta values
beta_ini = [0.01; 0.1; 0.2; 0.3; 0.4; 0.5];

% techniques for regressing loss: quantile regression (1); lowess
% regression (2)
reg_mode1 = 1;
reg_mode2 = 2;

% optimizer for the calibration: 'auto' uses fmincon (Optimization
% Toolbox) when available, otherwise a bounded fminsearch (base MATLAB)
solver = 'auto';

% boolean index to save figures or not: save (1); not save (0);
savefigbool = 1;

%% A2. SMAP dry-down extraction and gap-filling

if isempty(pixel_id)
    pixel_id = randi(size(smap_sm,2));
end

for i = pixel_id

    disp(['Target Pixel: ', num2str(i)]);
    tic;

    % locate the time series of volumetric soil moisture, precipitation,
    % and porosity in the targeted pixel
    phi_0 = phi(i);
    phi_p = phi(i);
    vsm_p = smap_sm(:,i);
    gpm_p = double(gpm_pp(:,i));

    % dry-down extraction
    disp('Extracting dry-down soil moisture...');
    [paras,lb,sm_outputs] = S2_smdd(tt,gpm_p,vsm_p,consec,ppmin,hourdif);

    % porosit extension: to preserve more space for segment C in loss function
    p1 = paras(2);
    p2 = paras(3);

    if p2 >= phi_p - 0.02
        phi_p = p2 + 0.1*(p2 - p1);  % Koster 2018
        phi_p = phi_p + 0.05;
    end


    % calibration of parameters using dry-down soil moisture
    disp('Calibrating optimal parameters...');
    idx_nonan = find(~isnan(vsm_p));
    idx_drydn = find(sm_outputs(:,2)==4);

    Rcal = nan(size(beta_ini,1),1);
    paras = nan(size(beta_ini,1),3);
    
    for j = 1:size(beta_ini,1)

    [acal,Zcal,bcal] = S3_optparms([tt_datenum,gpm_p,vsm_p],[lb(:,2),lb(:,5)],deltaT,p1,p2,phi_p,idx_drydn,beta_ini(j),reg_mode1,solver);
    [~, ts_cal, met_cal] = S4_smfilgaps([acal,Zcal,bcal],[tt_datenum,gpm_p,vsm_p],[lb(:,2),lb(:,5)],deltaT,p1,p2,phi_p,idx_drydn,reg_mode1); 
    Rcal(j) = met_cal(4);
    paras(j,:) = [acal,Zcal,bcal]; 

    end

    % best initial beta by R (first one if tied; max ignores NaN)
    [~, jbest] = max(Rcal);
    a1cal = paras(jbest,1);
    Z1cal = paras(jbest,2);
    b1cal = paras(jbest,3);

    % SMAP gap-filled soil moisture
    disp('Gapfilling SMAP soil moisture...');
    [qreg, ts_out, ~] = S4_smfilgaps([a1cal,Z1cal,b1cal],[tt_datenum,gpm_p,vsm_p],[lb(:,2),lb(:,5)],deltaT,p1,p2,phi_p,idx_nonan,reg_mode1);  
    lb(:,7) = lb(:,2).*qreg(1) + qreg(2); 

    % calibration of parameters based on lowess regression (Akbar 2018)
    [a2cal,Z2cal,~] = S3_optparms([tt_datenum,gpm_p,vsm_p],[lb(:,2),lb(:,5)],deltaT,p1,p2,phi_p,idx_drydn,0,reg_mode2,solver);  

end

%% A3. Figure plotting
rng(0);   % fixes the random display window chosen in S7_filledts_plot
disp('Gapfilling Completed! Start to plot relevant figures for visualization...');
% dry-down plot
[~] = S6_drydown_plot(tt,sm_outputs,idx_drydn,gpm_p,lb,p1,p2,phi_p,a1cal,a2cal,savefigbool,output_folder);

% gap-filled time series
[~] = S7_filledts_plot(tt,ts_out,savefigbool,output_folder);

%% A4. Data saving
disp('Data saving...');
tt_tab = table(tt,'VariableNames',{'utc_time'});
ts_out_tab = array2table(ts_out,"VariableNames",{'gpm_mmd','smap','loss','smap_sims','qf'});
ts_tab = [tt_tab,ts_out_tab];

lb_tab = array2table(lb,"VariableNames",{'dryd_order','sm_ini','sm_dif','tt_dif','loss','lowess_loss','quantile_loss'});

para_tab = [p1,p2,phi_0,phi_p,Z1cal,a1cal,b1cal,Z2cal,a2cal];
para_tab = array2table(para_tab,"VariableNames",{'min_dryd','max_dryd','phi0','phi1','Zq','aq','bq','Zl','al'});

output_file = fullfile(output_folder,'data_output_pixel.xlsx');
if exist(output_file,'file'); delete(output_file); end

writetable(ts_tab,output_file,'Sheet','ts_gapfilled');
writetable(lb_tab,output_file,'Sheet','loss_func');
writetable(para_tab,output_file,'Sheet','paras');

disp('Done...');
toc;


