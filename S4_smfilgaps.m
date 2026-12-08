% S4_smfilgaps.m: fill soil moisture gaps into the setting of 'deltaT' (12
%                 hours here) through the simplified water balance
%                 equation.
%
%
%
%  SYNTAX [qreg, ts_filled, met_val] =
%  S4_smfilgpas(ini_real,ts,LF,deltaT,p1,p2,phi,idx_validsm,reg_mode)
%
%
%
%
%  inputs: ini_real: parameters in their realistic ranges, including alpha,
%                    Z, and beta (1 * 3)
%
%          ts: a matrix composed of time series of datenum, precip, and
%              soil moisture (n * 3)
%          LF: a matrix of dry-down soil moisture and their losses (m * 2)
%          deltaT: time step in days (1 * 1)
%          p1: min dry-down soil moisture (1 * 1)
%          p2: max dry-down soil moisture (1 * 1)
%          phi: porosity (1 * 1)
%          idx_validsm: row index of soil moisture observations (k * 1)
%          reg_mode: regression technique (1 * 1): 1. quantile 
%                                                  2. lowess
%
%
%  outputs: qreg: regression parameters: slope and intercept (2 * 1)
%
%           ts_filled: a data matrix of gap-filled soil moisture:
%           precipitation, soil moisture observation, estimated moisture
%           loss, gap-filled soil moisture, quality flags (n * 5)
%
%           met_val: statistic metrics between observed soil moisture and
%           their corresponding simulations, including bias, RMSE, ubRMSE,
%           and R (1 * 4)
%
%
%  Runze Zhang, 08/2024
%
%

function [qreg, ts_filled, met_val] = S4_smfilgaps(ini_real,ts,LF,deltaT,p1,p2,phi,idx_validsm,reg_mode)

%% S0. Reading inputs and preparing parameters

alpha = ini_real(1);
Z = ini_real(2);          % mm
beta = ini_real(3);

utc_datetime = datetime(ts(:,1),'ConvertFrom','datenum');

pp = ts(:,2);  % mm/day
sm = ts(:,3);  % m3/m3

if reg_mode == 1    % quantile regression

    % one output only: skips the bootstrap confidence intervals, which are
    % not used here (same coefficients, much faster, no toolbox needed)
    qreg = S5_quantreg(LF(:,1),LF(:,2),beta,1);

else                % lowess regression

    y1 = lowess_fit(LF(:,1),LF(:,2),0.65);
    qreg(1) = (y1(end) - y1(1))/(LF(end,1) - LF(1,1));
    qreg(2) = y1(end) - qreg(1)*LF(end,1);

end

%% S1. Definitions of quality flags
qfs = zeros(size(sm,1),1);

% -1. NaN observations prior to the 1st valid SMAP soil moisture

% 1. 7-day threshold: if the slot between two consecutive SMAP observations
% are longer than 7 days, the simulated soil moisture beyond the 7-day
% range until the next valid SMAP observation will be flagged as 1.

% 2. Saturation warning: if the simulated soil moisture is equal to
% porosity, it will be flagged as 2.

% 3. Overdry warning: if the simulated soil moisture is equal to 0.02
% m3/m3, it will be flagged as 3.

% 4. SMAP observations: if the soil moisture is from SMAP observations, it
% will be flagged as 4. If SMAP observations are above porosity, the
% saturation warning will be covered by this flag. (should be pretty rare)

%% S2. Forward soil moisture simulation

sms = nan(size(sm,1),1);
los = nan(size(sm,1),1);

idx = find(~isnan(sm));
fstidx = idx(1);

% nan data before the first valid observation or start-up soil moisture
if fstidx > 1

    qfs(1:fstidx-1) = -1;

end

% find and mark consecutive soil moisture with gaps more than 7 days
utc_smap = utc_datetime(idx);
utc_diff = hours(diff(utc_smap));
utc_idx7 = find(utc_diff > 7 * 24);   % all gaps longer than 7 days
nstep7   = round(7/deltaT);             % number of deltaT steps in 7 days

if ~isempty(utc_idx7)

    for i = 1:size(utc_idx7,1)

        idx_temp1 = utc_idx7(i);      % time index of SMAP observation at t
        idx_temp2 = utc_idx7(i) + 1;  % time index of SMAP observation at t+1

        [~, idx_time1] = min(abs(ts(:,1) - datenum(utc_smap(idx_temp1)))); % row index in datenum for SMAP observations at t
        [~, idx_time2] = min(abs(ts(:,1) - datenum(utc_smap(idx_temp2)))); % row index in datenum for SMAP observations at t+1

        qfs(idx_time1 + nstep7: idx_time2 -1) = 1;

    end
end

% soil moisture gap-filling
sms(fstidx,1) = sm(fstidx,1);

% insert re-correction points
sms(idx_validsm) = sm(idx_validsm);

for j = fstidx+1:size(sms,1)

    if isnan(sms(j))

        loss_12hr = S4fun_loss(alpha,Z,sms(j-1),pp(j-1),p1,p2,deltaT,phi,qreg);
        sms(j) = sms(j-1) + (pp(j-1)./Z - loss_12hr).* deltaT;
        
        % this step has resulted in several porosity issues - should be
        % solved in future study
        if sms(j) > phi

            sms(j) = phi;
            loss_12hr = (pp(j-1)./Z) - (phi - sms(j-1))./deltaT;
            % tag low-quality filled-in soil moisture
            qfs(j) = 2;

        elseif sms(j) <= 0.02

            sms(j) = 0.02;
            loss_12hr = (pp(j-1)./Z) - (0.02 - sms(j-1))./deltaT;
            % tag low-quality filled-in soil moisture
            qfs(j) = 3;

        end

    else

        loss_12hr = (pp(j-1)./Z) - ((sms(j) - sms(j-1))./deltaT);

    end

    % loss at index t corresponds to difference between sm(t+1) and sm(t)
    los(j-1) = loss_12hr; % (m3/m3)/day

end

% tag normal-quality filled-in soil moisture
qfs(idx_validsm) = 4;

% output matrix
ts_filled = [pp,sm,los,sms,qfs];

%% S3. performance evaluation of gap-filled soil moisture

temp = [sm,sms];

[nan_rows,~] = find(isnan(temp));
temp(nan_rows,:) = [];

NN = size(temp,1);

% threshold of the minimum number of valid data

if NN >= 120

    bias = mean(temp(:,2) - temp(:,1),'omitnan');
    RMSE = sqrt(mean((temp(:,2) - temp(:,1)).^2));
    ubRMSE = sqrt(RMSE^2-bias^2);
    Rm = corrcoef(temp(:,1),temp(:,2));
    R = Rm(1,2);

    met_val = [bias,RMSE,ubRMSE,R];

else

    met_val = nan(1,4);

end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% sub-function 1: loss function where segments are defined following Akbar (2018)
function [loss] = S4fun_loss(alpha,Z,sm0,pp,p1,p2,deltaT,phi,qreg)

Lmin = p1*qreg(1) + qreg(2);
Lmax = p2*qreg(1) + qreg(2);

sm0(sm0<0.02) = 0.02;

if sm0 >= 0.02 && sm0 < p1

    loss = ((sm0 - 0.02) * Lmin)/(p1 - 0.02);            % Seg A

elseif sm0 >= p1 && sm0 < p2

    loss = sm0*qreg(1) + qreg(2);                              % Seg B

elseif sm0 >= p2 && sm0 <= phi

    loss = Lmax + alpha * (sm0 - p2);                    % Seg C

elseif sm0 > phi

    loss = pp/Z - (phi - sm0)/deltaT;                    % Seg D
end

end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%