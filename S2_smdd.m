% S2_smdd.m: extract dry-down segments based on the time series of datenum,
%            precipitation, soil moisture, and a few thresholds.
%
%
% SYNTAX     [Paras,LB,sm_outputs] = S2_smdd(tt,pp,sm,consec,ppmin,hourdif)
%
% inputs:    tt: datenum vector (n * 1)
%            pp: precipitation vector (n * 1)
%            sm: soil moisture vector (n * 1)
%            consec: threshold of minimum soil moisture observation
%            required for one valid dry-down segment (1 * 1)
%            ppmin: threshold below which precipitation is 0 (1 * 1)
%            hourdif: threshold of maximum hours between two consecutive
%            soil moisture observations in building dry-down segment (1 *
%            1)
%
%
% outputs:   Paras: [number of pixel-specific dry-down segments, p1, p2];
%            (1 * 3)
%
%            LB: [order of dry-down segments, initial soil moisture of a
%            dry-down limb, difference of consecutive dry-down soil
%            moisture, time difference of consecutive dry-down soil
%            moisture, loss rate in m3/m3/day, lowess regressed loss];
%            (m * 6)
%
%            sm_outputs:[soil moisture, category indicator, dry-down
%            order]; (n * 3)
%
%
%
%  Runze Zhang, 08/2024
%
%


function [Paras,LB,sm_outputs] = S2_smdd(tt,pp,sm,consec,ppmin,hourdif)


%% S0. prepare the empty matrixes
sm_outputs = nan(size(sm,1),3);
sm_outputs(:,1) = sm;

% soil moisture category indicator (nan, noise, non-dry-down, dry-down)
sm_idx = nan(size(sm,1),1);

% dry-down soil moisture orders
sm_idx2 = sm_idx;

%% S1. remove noisy soil moisture observation based on McColl 2017b and Akbar 2018
% use a varying threshold to avoid the truncate the drydowns or to form spurious drydowns

ind_nan = isnan(sm);
ind1 = find(~isnan(sm));

sm_idx(ind_nan) = 0;     % nan data

range_thresh = 0.01;     % Akbar 2018

sm1 = sm(ind1);

sm_var_thresh = (max(sm1) - min(sm1)) * range_thresh;
difsm1 = diff(sm1);
difsm1(abs(difsm1) <= sm_var_thresh) = nan;

ind1_noise = find(isnan(difsm1));
ind1_noise = ind1(ind1_noise + 1); % only identify the latter soil moisture as the noise one

sm(ind1_noise) = nan;
sm_idx(ind1_noise) = 1; % noise SM observations

%% S2. retain valid soil moisture and calculate their differences

ind2 = find(~isnan(sm));

sm2   = sm(ind2);
tt2   = tt(ind2);

% difsm: differences between any two successive SMAP observations
difsm = diff(sm2);

% diftt: time differences between any two successive SMAP observations (different from the actual SMAP observation time as here we considered the standard UTC time)
diftt = diff(tt2);

%% S3. calculation of precipitation accumulated between any two successive
%% soil moisture observations

% row number is consistent with 'difsm' == length('ind2') - 1
%% !!important!!: the pp(t) represents the precipitation from t to t+1!

pp_inter_all = nan(size(difsm,1),1);

for i = 1:size(difsm,1)

    ini_ind = ind2(i);
    end_ind = ind2(i+1)-1;

    pp_inter = pp(ini_ind:end_ind);

    % Since here we only care about if the precipitaiton between two soil
    % moisture observation exist or not, we don't have to retrieve the
    % actual precipitation volume'

    % pp_inter (mm/interval): precipitation between the corresponding SMAP consecutive observations
    pp_inter = sum(pp_inter,1,'omitnan');

    pp_inter(pp_inter <= ppmin) = 0;
    pp_inter_all(i,1) = pp_inter;
end

%% S4. identification and removal of non-dry-down soil moisture

% a1: dry-down segments: no rainfall between two successive soil moisture
difsm (pp_inter_all > 0) = nan;

% a2: the increment must be negative
difsm(difsm >= 0) = nan;

% a3: intervals between two successive SM observations should be no more
% than 48 hours
difsm(hours(diftt) > hourdif) = nan;

% find row indexes of no-nan and non-drydown soil moisture in 'difsm'
invalid_dd = find(isnan(difsm));

% For invalid 'difsm' - its parent data 'sm2', e.g., sm(t+1) - sm(t) could
% both be non-drydown soil moisture. Thus, we temporaily assumed they are
% all non-drydown soil moisture in the flag arrays only.

% However, they still could be dry down soil moisture and identified in the
% next step. For this case, their flags will be updated into 3 and 4.

invalid_dd_sm2 = [invalid_dd; invalid_dd+1];
invalid_dd_sm2 = unique(invalid_dd_sm2);

% the flag needs to be marked in the array of 'sm' instead of 'sm2'.
invalid_dd_sm = ind2(invalid_dd_sm2);
sm_idx(invalid_dd_sm) = 2;    % non-drydown soil moisture unsatisfied with the above screening.

% a4: one valid dry-down segments must contain at least two negative limbs
% or three soil moisture observations

% row indexes of valid drydown in 'difsm'
valid_dd = ~isnan(difsm);
changes_dd = diff([0;valid_dd;0]);

% rows in 'sm2' where dry-down starts and ends
dd_starts = find(changes_dd == 1);
dd_ends   = find(changes_dd == -1);

% the number of dry-down limbs
dd_length = (dd_ends - dd_starts);

% one effective dry-down segments needs two dry-down limbs
idx_valid_dds   = find(dd_length + 1 >= consec);
idx_invalid_dds = find(dd_length + 1 < consec);

% row index of single dry-down limbs soil moisture in 'sm2'(not used for
% dry-down segments development)

dd_starts_invalid = [dd_starts(idx_invalid_dds),dd_ends(idx_invalid_dds)];

% flag these non-effective dry-down soil moisture (not non-drydown) in 'sm'
sm_idx(ind2(dd_starts_invalid(:))) = 3; % non-drydown soil moisture due to one dry-down limb

% start and end rows in 'sm2' for valid dry-down segments

dd_starts = dd_starts(idx_valid_dds);
dd_ends = dd_ends(idx_valid_dds);

%% S5. build the loss function based on valid dry-down soil moisture
% in case that no valid dry-down segment is available
if size(dd_starts,1) == 0
    Paras = zeros(1,3);
    LB = [];
else

    % start and end rows in 'sm2' for valid dry-down segments, and their
    % dry-down time orders

    dd_info_sm2 = [dd_starts,dd_ends,(1:1:size(dd_starts,1)).'];
    sm2_dd = [];

    for j = 1:size(dd_info_sm2,1)

        % row index of dry-down soil moisture in 'sm'
        smdd_valid_idx = ind2(dd_info_sm2(j,1):dd_info_sm2(j,2));
    
        % flag these soil moisture data in 'sm'
        sm_idx(smdd_valid_idx) = 4;  % dry-down soil moisture
        sm_idx2(smdd_valid_idx) = ones(size(smdd_valid_idx,1),1).*j;

        % initial dry-down soil moisture of each limb
        smi_from_sm2 = sm2(dd_info_sm2(j,1):dd_info_sm2(j,2)-1);

        % soil moisture difference of each valid dry-down limb
        dif_from_sm2 = difsm(dd_info_sm2(j,1):dd_info_sm2(j,2)-1);
        
        % time difference in days between two dry-down soil moisture
        tif_from_sm2 = hours(diftt(dd_info_sm2(j,1):dd_info_sm2(j,2)-1))/24;
        
        % loss = abs(soil moisture difference)/day
        los_smi = abs(dif_from_sm2)./tif_from_sm2;

        % the order of jth dry-down segments
        dd_idx = ones(size(los_smi,1),1)*j;

        % dry-down order, initial soil moisture, difsm, tifsm (day), loss
        % (m3/m3/day)
        dd_idv = [dd_idx,smi_from_sm2,dif_from_sm2,tif_from_sm2,los_smi];
        sm2_dd = [sm2_dd;dd_idv];
    end

    LB = sortrows(sm2_dd,2);
    p1 = min(LB(1,2));
    p2 = max(LB(end,2));

    % estimated loss using 'lowess' with a span of 0.65 as described in
    % Akbar (2018)
    y1 = smooth(LB(:,2),LB(:,5),0.65,'lowess');

    % dry-down order; initial sm, difsm,tifsm, loss, lowess-0.65
    LB = [LB,y1];

    % the number of dry-down segements; min dry-down soil moisture; max 
    % dry-down soil moisture
    Paras = [j,p1,p2];

    % smap soil moisture; group index; dry-down order index
    sm_outputs(:,2) = sm_idx;
    sm_outputs(:,3) = sm_idx2;
end


end