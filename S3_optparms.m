% S3_optparms.m: use 'fmincon', nonlinear optimization, to determine the
%                     optimal values for parameter alpha, Z, and beta 
%                     required for constructing the pixel specific loss 
%                     function and water balance equation using dry-down 
%                     soil moisture.
%
%
%  SYNTAX  [alpha, Z, beta] =
%  S3_optparms(ts,LF,deltaT,p1,p2,phi,idx_drydsm, beta_ini, reg_mode)
%
%
%  inputs: ts: a matrix composed of time series of datenum, precip, and
%              soil moisture (n * 3)
%          LF: a matrix of dry-down soil moisture and their losses (m * 2)
%          deltaT: time step in days (1 * 1)
%          p1: min dry-down soil moisture (1 * 1)
%          p2: max dry-down soil moisture (1 * 1)
%          phi: porosity (1 * 1)
%          idx_drydsm: row index of dry-down soil moisture (k * 1)
%          beta_ini: a few guess values for beta (s * 1)
%          reg_mode: regression technique (1 * 1): 1. quantile 
%                                                  2. lowess
%
%
%  outputs: alpha: parameter used to build segment C of loss function (1 * 1)
%
%           Z: hydrologic path used to build water balance equation (1 * 1)
%
%           beta: parameter for quantile regression to build segment B of
%                 loss function (1 * 1)
%
%
%
%  Runze Zhang, 08/2024
%
%
function [alpha, Z, beta] = S3_optparms(ts,LF,deltaT,p1,p2,phi,idx_drydsm,beta_ini,reg_mode)


%% S0. Optimization Function Setting
options = optimoptions('fmincon','Display','off');
options.UseParallel = false;
options.FunctionTolerance = 1e-03;
options.ConstraintTolerance = 1e-03;
options.OptimalityTolerance = 1e-03;
options.StepTolerance = 1e-03;
options.MaxFunctionEvaluations = 300;
options.MaxIterations = 100;

% initial values (normalized between 0 and 1) for optimizaiton, including 
% alpha (loss function-SegC), deltaZ (hydrolologic length), and beta
% (quantile regression for loss - SegB)
ini_norm = [0.2; 0.66; beta_ini];

% boundary and additional constraints
Aeq = [];
beq = [];
lb  = zeros(3,1);
ub  = ones(3,1);

% optimization: to obtain the optimal alpha, beta, and Z that minimizes
% difference between the simulated and observed soil moisture

opt_norm = fmincon(@(x)S3sub_funcost(x,ts,LF,deltaT,p1,p2,phi,idx_drydsm,reg_mode),ini_norm,[],[],Aeq,beq,lb,ub,[],options);

% convert of optimal parameters into their realistic ranges
opt_real = S3sub_convini(opt_norm);

alpha = opt_real(1);
Z = opt_real(2);
beta = opt_real(3);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% sub-function 1: objective function to minimize differences between re-constructed and SMAP dry-down soil moisture

function [err] = S3sub_funcost(ini_norm,ts,LF,deltaT,p1,p2,phi,idx_drydsm,reg_mode)

ini_real = S3sub_convini(ini_norm);
[~, ~, met_cal] = S4_smfilgaps(ini_real,ts,LF,deltaT,p1,p2,phi,idx_drydsm,reg_mode);

% objective function: objfunc = E[sqrt((sim - obs)^2)]
err = double(met_cal(2));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% sub-function 2: convert parameters from [0, 1] to their realistic ranges

function ini_real = S3sub_convini(ini_norm)

LB_real = [ 0;  0; 0];
UB_real = [10;500; 1];

ini_real = LB_real + (UB_real - LB_real).* ini_norm;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%