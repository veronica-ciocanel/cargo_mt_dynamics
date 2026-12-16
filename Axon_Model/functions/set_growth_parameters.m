
%Set growth parameters from Minimal Mechanisms paper

% Heuristically-informed parameters
N = nr_MTs;       % nondim            - number of MTs
%L_star  % microns           - desired steady state
L_0    = L_star; % microns           - characteristic length scale for switching

% Experimentally-informed quantities
%   Growth parameters source:      plus-ends run length quantification.xlsx
%   Catastrophe parameters source: 3-31_Catastrophe_parameters.xlsx
% plus end
vgrow_max     = 9;       % microns/min, from data: max = 13.33 microns/min, max_sec = 9.23 microns/min
vgrow_avg     = 6;       % microns/min, from data: average = 5.76 microns/min
vcat_max      = 6;       % microns/min, from data: average = 0.1 microns/sec (0.1*60)
tau_grow_avg  = 2;       % min; average time in growth at plus end

% minus end
gminus_avg = 0.75;  % microns/min, poly speed at - end; Taken from upperbound of 2019 data
catminus   = 3.575; % microns/min, shrinking speed at - end; Based on Pankajam's 4 observed depoly events, Oct 2021
tau_grow_avg_minus = 4; % min; average time in growth at - end

% Check free parameter
if gamma_param>1/(L_star*max(tau_grow_avg,tau_grow_avg_minus)) || gamma_param<0
    warning('set_growth_parameters:GammaOutsideBounds', ...
        'gamma_param is outside the allowed bounds.');
end

% Initial parameterization
lambda_gc_avg   = 1/tau_grow_avg; % 1/min; 0.5
lambda_gc_minus = 1/tau_grow_avg_minus; % 1/min; 0.25
lambda_gc_star_minus = lambda_gc_minus;

% Set parameters for simulation/Implied model parameters
vgrowplus  = vgrow_max;
vcatplus   = vcat_max;
lambda_gc  = lambda_gc_avg;
gminus     = gminus_avg*(vgrow_max/vgrow_avg);
lambda_min = 0.05; % min value for rate

% Parameters to be derived:
%   1. alpha
%   2. Fp5            - amount of tubulin for half growth velocity
%   3. lambda_cg, +   - characteristic switch rate at L0 (at plus end)
%   4. lambda_cg, -   - characteristic switch rate at L0 (at minus end)
%   5. L_critical

% 1. alpha
eta = gamma_param*L_0/lambda_gc_avg; % use plus end lambda/tau_g because + end runs dominate dynamics
alpha_param = 1+eta;

% 2. Fp5 - set Fp5 to be what it is for the basecase
Fp5 = (vgrow_max/vgrow_avg - 1)*(T_tot-N*L_star);

% 3. lambda_cg,+
z = log(2)*gamma(1+1/alpha_param)*vgrow_avg*tau_grow_avg/L_star;
fun = @(w) w*exp(-w^alpha_param) - z; % function to find th zero of
w0 = 0.4;          % initial condition for w
w = fzero(fun,w0); % solve for w

lambda_cg     = vcat_max*log(2)*gamma(1+1/alpha_param)/(L_star*w);
lambda_cg_avg = lambda_cg;

% 4. lambda_cg,-
lambda_cg_minus = lambda_cg*(catminus/vcat_max)*(vgrow_avg*tau_grow_avg)/(gminus_avg*tau_grow_avg_minus);

% 5. Print out L_crit
Lcrit = vcat_max*log(2)/lambda_cg

% Print out rho
rho = vgrow_max/vcat_max*lambda_cg/(lambda_gc_avg - gamma_param*(L_star - L_0))

% for saving video
m_star = N*L_star/T_tot;

% Polymerization/depolymerization speeds and rates speeds
gplus    = vgrowplus;     % polymerization speeds of + ends in microns per minute
catplus  = vcatplus;      % shrinking speeds of + ends in catastrophe in microns pfer minute (0.1 microns/s)

mean_growth_plus  = 1/lambda_gc; %calculated from Jan 23;
% 120/60;   % mean duration of + end growth in minutes

mean_growth_minus = 1/lambda_gc_minus; %244/60;   % mean duration of - end growth in minutes
mean_cat_plus     = 1/lambda_cg;   % mean duration of catastrophe at + ends in minutes (Based on Pankajam s data)
mean_cat_minus    = 1/lambda_cg_minus;   %16/60;    % mean duration of catastrophe at - ends in minutes (Based on Pankajam s 4 observed depoly events, Oct 2021)
% Rates
rate_growth_plus  = 1/mean_cat_plus;
rate_growth_minus = 1/mean_cat_minus;
rate_cat_plus     = 1/mean_growth_plus;
rate_cat_minus    = 1/mean_growth_minus;

char_length = L_0;

b_plus = 1./mean_growth_plus - gamma_param*char_length;

b_minus = 1./mean_growth_minus - gamma_param*char_length;