%% MinimalMechanisms_code.m
% Stochastic simulation of microtubule (MT) length regulation under two possible
% length-regulating mechanisms: 
%   1. A shared, limited tubulin pool.
%   2. Length-dependent catastrophe.
%
% Accompanies:
%   Nelson, A.C., Rolls, M.M., Ciocanel, M.-V., McKinley, S.A. (2024).
%   "Minimal Mechanisms of Microtubule Length Regulation in Living Cells."
%   Bulletin of Mathematical Biology 86, 58.
%   https://link.springer.com/article/10.1007/s11538-024-01279-z
%   Preprint: https://arxiv.org/abs/2310.13666
%
% Assumptions: 
%   1. Each of N MTs has a plus end and a minus end. 
%   2. Each end switches between growth (state 1) and catastrophe/shrinking 
%   (state 2) as a continuous-time Markov process, simulated with fixed 
%   time steps of T = 1 s. 
%   3. Growth draws on a shared free-tubulin pool (Michaelis-Menten-like 
%   speed). Tubulin released by shrinking returns to the pool after an 
%   exponential delay.
%   4. The growth-to-catastrophe rate may depend linearly on MT length (gamma).
%
% Requires: MATLAB R2016b or later and the Statistics and Machine Learning
% Toolbox (exprnd, gaminv).

close all
clear
tic

%% User options
save_video = 1;   % 1: save an .mp4 of the MTs evolving over time
save_data  = 0;   % 1: save steady-state MT lengths (for restarting runs)
% rng(1);         % uncomment for reproducible runs

%% Model parameters
% Heuristically informed parameters
N      = 20;      % number of MTs
L_star = 35;      % microns, target steady-state length
L_0    = L_star;  % microns, characteristic length for length-dependent switching

% Investigated parameters
gamma_param = 0;        % 1/(micron*min), length-dependent catastrophe slope
T_tot       = 150*N;    % microns, total tubulin in the system

if T_tot < N*L_star
    error('T_tot must be at least N*L_star.');
end

% Experimentally informed parameters (plus end, from Feng et al.
% (https://rupress.org/jcb/article/218/7/2309/120957/Patronin-mediated-minus-end-growth-is-required-for)
vgrow_max    = 9;   % microns/min, maximum growth speed
vgrow_avg    = 6;   % microns/min, average growth speed
vcat_max     = 6;   % microns/min, shrinking speed
tau_grow_avg = 2;   % min, mean time in growth

% Experimentally informed parameters (minus end, from Feng et al. 
% (https://rupress.org/jcb/article/218/7/2309/120957/Patronin-mediated-minus-end-growth-is-required-for)
gminus_avg         = 0.75;   % microns/min, growth speed
catminus           = 3.575;  % microns/min, shrinking speed
tau_grow_avg_minus = 4;      % min, mean time in growth

if gamma_param > 1/(L_star*max(tau_grow_avg, tau_grow_avg_minus)) || gamma_param < 0
    warning('gamma_param is outside the recommended bounds.');
end

%% Derived parameters (see parameterization procedure in the paper)
lambda_gc_avg        = 1/tau_grow_avg;        % 1/min, plus-end growth -> catastrophe
lambda_gc_minus      = 1/tau_grow_avg_minus;  % 1/min, minus-end growth -> catastrophe
lambda_gc_star_minus = lambda_gc_minus;

vgrowplus  = vgrow_max;
vcatplus   = vcat_max;
lambda_gc  = lambda_gc_avg;
gminus     = gminus_avg*(vgrow_max/vgrow_avg);  % maximum minus-end growth speed
lambda_min = 0.01;                              % 1/min, floor on switching rates

% 1. alpha (plus-end runs dominate, so use plus-end lambda)
eta         = gamma_param*L_0/lambda_gc_avg;
alpha_param = 1 + eta;

% 2. Fp5: free tubulin giving half the maximum growth speed
Fp5 = (vgrow_max/vgrow_avg - 1)*(T_tot - N*L_star);

% 3. lambda_cg (plus end): catastrophe -> growth rate
z   = log(2)*gamma(1 + 1/alpha_param)*vgrow_avg*tau_grow_avg/L_star;
fun = @(w) w.*exp(-w.^alpha_param) - z;
w   = fzero(fun, 0.4);
lambda_cg     = vcat_max*log(2)*gamma(1 + 1/alpha_param)/(L_star*w);
lambda_cg_avg = lambda_cg;

% 4. lambda_cg (minus end)
lambda_cg_minus = lambda_cg*(catminus/vcat_max)*(vgrow_avg*tau_grow_avg) ...
                  /(gminus_avg*tau_grow_avg_minus);

% 5. Critical length and rho
Lcrit = vcat_max*log(2)/lambda_cg;
rho   = vgrow_max/vcat_max*lambda_cg/(lambda_gc_avg - gamma_param*(L_star - L_0));
fprintf('Lcrit = %.4f microns, rho = %.4f\n', Lcrit, rho);

%% Simulation settings
T      = 1/60;   % min, time step (1 s)
tmax   = 5*60;   % min, simulation length
burnin = 2*60;   % min, statistics are also reported after this time

limited_polydepoly = 1;     % 1: growth limited by free tubulin, 0: unlimited
MM_term            = 1;     % 1: Michaelis-Menten-like dependence on free tubulin
km                 = Fp5;   % tubulin "saturation concentration"

waitingtime = 5*T;   % min, mean delay before released tubulin is reusable
max_tubulin = T_tot;

init_leng    = 1;    % microns, initial MT length
range_init_x = 2;    % microns, minus ends start uniformly in [-2, 2]
seed_leng    = 0;    % microns, length of a fully depolymerized MT

%% Initialization
timevec = 0:T:tmax;
nT      = length(timevec);

xmin = zeros(N, nT);  % minus-end positions
xplus = zeros(N, nT); % plus-end positions
xmin(:,1)  = 2*range_init_x*rand(N,1) - range_init_x;
xplus(:,1) = xmin(:,1) + init_leng;

enter_stateminus = randi(2, N, 1);  % 1: growth, 2: catastrophe
enter_stateplus  = randi(2, N, 1);
exit_stateminus  = enter_stateminus;
exit_stateplus   = enter_stateplus;
mt    = [xmin(:,1), xplus(:,1)];
yrand = rand(N,1);                  % vertical positions for plotting

exit_stateminus_time      = zeros(nT, N);
exit_stateplus_time       = zeros(nT, N);
exit_stateminus_time(1,:) = exit_stateminus;
exit_stateplus_time(1,:)  = exit_stateplus;

pi_g    = zeros(nT, 1);  % number of plus ends in growth
pi_g(1) = sum(exit_stateplus == 1);

% Times (and time indices) at which each MT fully depolymerizes
mt_lifespan       = repmat({0}, N, 1);
mt_lifespan_index = repmat({0}, N, 1);

leng_mt         = zeros(N, nT);
leng_mt(:,1)    = init_leng;
tub_mt          = zeros(N, nT);
tub_mt(:,1)     = init_leng;
tub_free        = zeros(1, nT);   % free, available tubulin
tub_unavailable = zeros(1, nT);   % released tubulin still in delay
enter_freetub   = max_tubulin - sum(tub_mt(:,1));

gplus   = vgrowplus;
catplus = vcatplus;

mean_cat_plus  = 1/lambda_cg;
mean_cat_minus = 1/lambda_cg_minus;
rate_cat_plus  = lambda_gc;
rate_cat_minus = lambda_gc_minus;

% Length-dependent catastrophe: rate = b + gamma*L, with rate = lambda at L_0
b_plus  = rate_cat_plus  - gamma_param*L_0;
b_minus = rate_cat_minus - gamma_param*L_0;

exit_freetub_aftercat = 0;  % tubulin released but not yet available

if save_video
    videoname = sprintf('%s_video_tubulin%g_L0%g_mstar%g_gamma%s.mp4', ...
        datestr(now, 'yyyy-mm-dd'), T_tot/N, L_0, N*L_star/T_tot, ...
        strrep(num2str(gamma_param, '%.e'), '.', ''));
    writerObj = VideoWriter(videoname, 'MPEG-4');
    writerObj.FrameRate = 5;
    open(writerObj);
    hFig = figure(1);
    set(hFig, 'Color', 'w');
end
steps_per_min = round(1/T);

%% Time loop
for t = 1:nT-1
    exit_freetub = enter_freetub;
    leng_mt_temp = leng_mt(:,t);

    % Switching rates
    if gamma_param ~= 0
        rate_cat_plus_vec  = max(lambda_min, b_plus  + gamma_param*leng_mt_temp);
        rate_cat_minus_vec = max(lambda_min, b_minus + gamma_param*leng_mt_temp);
    else
        rate_cat_plus_vec  = ones(size(leng_mt_temp))*rate_cat_plus;
        rate_cat_minus_vec = ones(size(leng_mt_temp))*rate_cat_minus;
    end

    % Exponential waiting times in each state
    tau_grow_plus_vec  = exprnd(1./rate_cat_plus_vec);
    tau_cat_plus_vec   = exprnd(ones(N,1)*mean_cat_plus);
    tau_grow_minus_vec = exprnd(1./rate_cat_minus_vec);
    tau_cat_minus_vec  = exprnd(ones(N,1)*mean_cat_minus);

    % Classify each end by its states over the step:
    %   eg_eg : enters growth, stays in growth
    %   eg_ec : enters growth, switches to catastrophe
    %   eg_c_eg: enters growth, catastrophe, then back to growth
    %   ec_ec : enters catastrophe, stays in catastrophe
    %   ec_eg : enters catastrophe, switches to growth
    % Shrinking is applied first (releasing tubulin), then growth.

    % Plus end
    eg_eg_plus   = find(tau_grow_plus_vec > T & enter_stateplus == 1);
    eg_ec_plus   = find(tau_grow_plus_vec + tau_cat_plus_vec > T & ...
                        tau_grow_plus_vec < T & enter_stateplus == 1);
    eg_c_eg_plus = find(tau_grow_plus_vec < T & ...
                        tau_grow_plus_vec + tau_cat_plus_vec < T & enter_stateplus == 1);
    ec_ec_plus   = find(tau_cat_plus_vec > T & enter_stateplus == 2);
    ec_eg_plus   = find(tau_cat_plus_vec < T & enter_stateplus == 2);

    % Minus end
    eg_eg_minus   = find(tau_grow_minus_vec > T & enter_stateminus == 1);
    eg_ec_minus   = find(tau_grow_minus_vec + tau_cat_minus_vec > T & ...
                         tau_grow_minus_vec < T & enter_stateminus == 1);
    eg_c_eg_minus = find(tau_grow_minus_vec < T & ...
                         tau_grow_minus_vec + tau_cat_minus_vec < T & enter_stateminus == 1);
    ec_ec_minus   = find(tau_cat_minus_vec > T & enter_stateminus == 2);
    ec_eg_minus   = find(tau_cat_minus_vec < T & enter_stateminus == 2);

    %% Shrinking phase
    dist_plus  = zeros(N,1);
    dist_minus = zeros(N,1);

    dist_plus(ec_ec_plus)   = -catplus*T;
    dist_plus(ec_eg_plus)   = -catplus*tau_cat_plus_vec(ec_eg_plus);
    dist_plus(eg_ec_plus)   = -catplus*(T - tau_grow_plus_vec(eg_ec_plus));
    dist_plus(eg_c_eg_plus) = -catplus*tau_cat_plus_vec(eg_c_eg_plus);

    dist_minus(ec_ec_minus)   = -catminus*T;
    dist_minus(ec_eg_minus)   = -catminus*tau_cat_minus_vec(ec_eg_minus);
    dist_minus(eg_ec_minus)   = -catminus*(T - tau_grow_minus_vec(eg_ec_minus));

    dist_minus(eg_c_eg_minus) = -catminus*tau_cat_minus_vec(eg_c_eg_minus);

    % Shrinking releases tubulin into the delayed pool
    if limited_polydepoly == 1
        exit_freetub_aftercat = exit_freetub_aftercat - sum(dist_plus + dist_minus);
    end

    xmin(:,t+1)  = xmin(:,t)  - dist_minus;
    xplus(:,t+1) = xplus(:,t) + dist_plus;
    leng_mt(:,t+1) = xplus(:,t+1) - xmin(:,t+1);
    tub_mt(:,t+1)  = leng_mt(:,t+1);

    % MTs that shrank past zero length are reseeded at their minus end.
    % They keep the exit state assigned below, so a MT that ends the step
    % in catastrophe stays at zero length until it is rescued.
    completecat = find(leng_mt(:,t+1) < 0);
    xmin(completecat,t+1)  = xmin(completecat,t);
    xplus(completecat,t+1) = xmin(completecat,t) + seed_leng;

    if limited_polydepoly == 1
        % Release exactly the tubulin these MTs held at the start of the step
        tub_mt(completecat,t+1) = 0;
        exit_freetub_aftercat = exit_freetub_aftercat ...
            + sum(dist_plus(completecat) + dist_minus(completecat)) ...
            + sum(leng_mt(completecat,t));
    end
    leng_mt(completecat,t+1) = 0;

    % Released tubulin becomes available after an exponential delay
    if limited_polydepoly == 1
        p_avail = 1 - exp(-T/waitingtime);
        exit_freetub          = exit_freetub + exit_freetub_aftercat*p_avail;
        exit_freetub_aftercat = exit_freetub_aftercat*(1 - p_avail);
    end

    %% Growth phase
    dist_plus  = zeros(N,1);
    dist_minus = zeros(N,1);

    dist_plus(eg_eg_plus)   = gplus*T;
    dist_plus(ec_eg_plus)   = gplus*(T - tau_cat_plus_vec(ec_eg_plus));
    dist_plus(eg_ec_plus)   = gplus*tau_grow_plus_vec(eg_ec_plus);
    dist_plus(eg_c_eg_plus) = gplus*(T - tau_cat_plus_vec(eg_c_eg_plus));

    dist_minus(eg_eg_minus)   = gminus*T;
    dist_minus(ec_eg_minus)   = gminus*(T - tau_cat_minus_vec(ec_eg_minus));
    dist_minus(eg_ec_minus)   = gminus*tau_grow_minus_vec(eg_ec_minus);
    dist_minus(eg_c_eg_minus) = gminus*(T - tau_cat_minus_vec(eg_c_eg_minus));

    % No growth for MTs that fully depolymerized this step
    dist_plus(completecat)  = 0;
    dist_minus(completecat) = 0;

    % Exit states
    exitstate_plus  = zeros(N,1);
    exitstate_minus = zeros(N,1);
    exitstate_plus([eg_eg_plus; ec_eg_plus; eg_c_eg_plus]) = 1;
    exitstate_plus([eg_ec_plus; ec_ec_plus])               = 2;
    exitstate_minus([eg_eg_minus; ec_eg_minus; eg_c_eg_minus]) = 1;
    exitstate_minus([eg_ec_minus; ec_ec_minus])                = 2;

    % Alter exit states if completely depolymerized to growting state
    exitstate_minus(completecat) = 1;
    exitstate_plus(completecat) = 1;

    if limited_polydepoly == 1
        % Growth speed depends on free tubulin
        if MM_term
            mm_factor  = exit_freetub/(km + exit_freetub);
            dist_minus = mm_factor*dist_minus;
            dist_plus  = mm_factor*dist_plus;
        end

        % If demand exceeds supply, share free tubulin proportionally
        totalgrowth = sum(dist_minus + dist_plus);
        if totalgrowth > exit_freetub
            dist_plus  = dist_plus/totalgrowth*exit_freetub;
            dist_minus = dist_minus/totalgrowth*exit_freetub;
        end
    end

    exit_freetub = exit_freetub - sum(dist_plus + dist_minus);
    if exit_freetub < eps
        exit_freetub = 0;
    end

    xmin(:,t+1)  = xmin(:,t+1)  - dist_minus;
    xplus(:,t+1) = xplus(:,t+1) + dist_plus;

    %% Update state
    mt             = [xmin(:,t+1), xplus(:,t+1)];
    leng_mt(:,t+1) = xplus(:,t+1) - xmin(:,t+1);
    tub_mt(:,t+1)  = leng_mt(:,t+1);
    tub_free(t+1)        = exit_freetub;
    tub_unavailable(t+1) = exit_freetub_aftercat;

    exit_stateminus  = exitstate_minus;
    exit_stateplus   = exitstate_plus;
    enter_stateminus = exit_stateminus;
    enter_stateplus  = exit_stateplus;

    % Tubulin conservation check
    if limited_polydepoly == 1 && ...
            abs(exit_freetub + exit_freetub_aftercat - (max_tubulin - sum(tub_mt(:,t+1)))) > 1e-6
        error('Tubulin is not conserved at step %d.', t);
    end

    enter_freetub = exit_freetub;

    % Record MTs that reached zero length this step
    cat_end = find(leng_mt(:,t+1) == 0 & leng_mt(:,t) ~= 0);
    for k = 1:length(cat_end)
        i = cat_end(k);
        mt_lifespan{i}       = [mt_lifespan{i}; timevec(t)];
        mt_lifespan_index{i} = [mt_lifespan_index{i}; t];
    end

    exit_stateminus_time(t+1,:) = exit_stateminus;
    exit_stateplus_time(t+1,:)  = exit_stateplus;
    pi_g(t+1) = sum(exit_stateplus == 1);

    %% Video frame (once per simulated minute)
    if save_video && mod(t-1, steps_per_min) == 0
        figure(hFig);
        clf;
        hold on
        for l = 1:N
            plot(mt(l,:), [yrand(l), yrand(l)], 'Color', 'k', 'LineWidth', 6);
        end
        hold off
        xlim([-100, 200])
        ylim([0, 1])
        title(['time: ' num2str(timevec(t)) ' min'])
        set(gca, 'FontSize', 20)
        writeVideo(writerObj, getframe(hFig));
    end
end

if save_video
    close(writerObj);
end
fprintf('Mean final MT length: %.4f microns\n', mean(leng_mt(:,end)));

%% Post-processing: lifespans
for i = 1:N
    mt_lifespan{i}       = diff([mt_lifespan{i}; timevec(end)]);
    mt_lifespan_index{i} = [mt_lifespan_index{i}; nT];
end
mt_lifespanmat = cell2mat(mt_lifespan);  % min, durations between full depolymerizations

%% Post-processing: growth/catastrophe periods, speeds and switch counts
% Computed over each MT lifespan, for the whole run and after burn-in (_bi).
% Period lengths are in time steps; speeds in microns/min.
idx_bi = find(timevec > burnin, 1);

empty = struct('grow_len', [], 'cat_len', [], 'grow_speed', [], ...
               'cat_speed', [], 'n_g2c', 0, 'n_c2g', 0);
stats_plus     = empty;  stats_minus    = empty;
stats_plus_bi  = empty;  stats_minus_bi = empty;

for i = 1:N
    life_idx = mt_lifespan_index{i};
    startindex = 1;
    for qq = 2:length(life_idx)
        end_index = life_idx(qq);
        seg = startindex:end_index;
        stats_minus = add_period_stats(stats_minus, exit_stateminus_time(seg,i), xmin(i,seg), T);
        stats_plus  = add_period_stats(stats_plus,  exit_stateplus_time(seg,i),  xplus(i,seg), T);

        if end_index > idx_bi
            seg = max(startindex, idx_bi):end_index;
            stats_minus_bi = add_period_stats(stats_minus_bi, exit_stateminus_time(seg,i), xmin(i,seg), T);
            stats_plus_bi  = add_period_stats(stats_plus_bi,  exit_stateplus_time(seg,i),  xplus(i,seg), T);
        end
        startindex = end_index;
    end
end

% Growth/shrink speeds by end (microns/min)
speeds_plus_g_lifespan     = stats_plus.grow_speed;
speeds_plus_c_lifespan     = stats_plus.cat_speed;
speeds_minus_g_lifespan    = stats_minus.grow_speed;
speeds_minus_c_lifespan    = stats_minus.cat_speed;
speeds_plus_g_lifespan_bi  = stats_plus_bi.grow_speed;
speeds_plus_c_lifespan_bi  = stats_plus_bi.cat_speed;
speeds_minus_g_lifespan_bi = stats_minus_bi.grow_speed;
speeds_minus_c_lifespan_bi = stats_minus_bi.cat_speed;

%% Emergent switching rates (1/min) with 95% gamma credible intervals
% rate = (number of switches)/(total time in the state before switching)
sw = struct();
sw.plus_g2c     = switch_rate(stats_plus.n_g2c,     sum(stats_plus.grow_len)/60);
sw.plus_c2g     = switch_rate(stats_plus.n_c2g,     sum(stats_plus.cat_len)/60);
sw.minus_g2c    = switch_rate(stats_minus.n_g2c,    sum(stats_minus.grow_len)/60);
sw.minus_c2g    = switch_rate(stats_minus.n_c2g,    sum(stats_minus.cat_len)/60);
sw.plus_g2c_bi  = switch_rate(stats_plus_bi.n_g2c,  sum(stats_plus_bi.grow_len)/60);
sw.plus_c2g_bi  = switch_rate(stats_plus_bi.n_c2g,  sum(stats_plus_bi.cat_len)/60);
sw.minus_g2c_bi = switch_rate(stats_minus_bi.n_g2c, sum(stats_minus_bi.grow_len)/60);
sw.minus_c2g_bi = switch_rate(stats_minus_bi.n_c2g, sum(stats_minus_bi.cat_len)/60);

%% Summary statistics after burn-in
later = idx_bi:nT;
plus_vel  = diff(xplus(:,later), 1, 2)/T;
minus_vel = diff(xmin(:,later),  1, 2)/T;

final_velocity_plus      = mean(plus_vel(plus_vel > 0));
final_velocity_plus_std  = std(plus_vel(plus_vel > 0));
final_velocity_minus     = mean(-minus_vel(-minus_vel > 0));
leng_after_bi            = leng_mt(:, round(burnin/T):end);
final_length             = mean(leng_after_bi(:));
final_length_std         = std(leng_after_bi(:));
final_pig                = mean(pi_g(round(burnin/T):end));
final_pig_std            = std(pi_g(round(burnin/T):end));

fprintf('\nAfter burn-in (t > %g min):\n', burnin);
fprintf('  Mean MT length:          %.3f +/- %.3f microns\n', final_length, final_length_std);
fprintf('  Mean plus-end growth:    %.3f microns/min\n', final_velocity_plus);
fprintf('  Mean minus-end growth:   %.3f microns/min\n', final_velocity_minus);
fprintf('  Plus ends in growth:     %.2f +/- %.2f\n', final_pig, final_pig_std);
names = fieldnames(sw);
fprintf('Switching rates (1/min, 95%% interval):\n');
for k = 1:numel(names)
    s = sw.(names{k});
    fprintf('  %-14s %.4f  [%.4f, %.4f]\n', names{k}, s.rate, s.lower, s.upper);
end

toc

%% Save steady-state data for restarting runs
leng_mt_SS = leng_mt(:,end);
if save_data == 1
    if ~exist('data_SS', 'dir'), mkdir('data_SS'); end
    save(fullfile('data_SS', ['gamma' num2str(gamma_param) '_T' num2str(T_tot) '.mat']), ...
        'leng_mt_SS', 'enter_stateminus', 'enter_stateplus', 'enter_freetub', ...
        'N', 'L_star', 'L_0', 'gamma_param', 'T_tot', ...
        'vgrow_max', 'vgrow_avg', 'vcat_max', 'tau_grow_avg', ...
        'gminus_avg', 'catminus', 'tau_grow_avg_minus', 'lambda_min', ...
        'lambda_gc_avg', 'lambda_gc_minus', 'lambda_gc_star_minus', ...
        'vgrowplus', 'vcatplus', 'lambda_gc', 'gminus', 'eta', 'alpha_param', ...
        'Fp5', 'lambda_cg', 'lambda_cg_avg', 'lambda_cg_minus', 'Lcrit')
end

%% Local functions
function stats = add_period_stats(stats, states, pos, T)
% Split one lifespan segment of an MT end into growth and catastrophe
% periods and append their lengths (time steps), mean speeds and switch counts.
switch_idx = find(diff(states) ~= 0);
bounds  = [0; switch_idx(:); length(states)];
lengths = diff(bounds);

speeds = zeros(size(lengths));
s = 1;
for k = 2:length(bounds)
    e = bounds(k);
    speeds(k-1) = (pos(e) - pos(s))/((e - s)*T);
    s = e;
end

n = length(lengths);
if states(1) == 2   % first period is catastrophe
    cat_sel = (1:2:n)';  grow_sel = (2:2:n)';
else
    cat_sel = (2:2:n)';  grow_sel = (1:2:n)';
end

stats.cat_len    = [stats.cat_len;    lengths(cat_sel)];
stats.grow_len   = [stats.grow_len;   lengths(grow_sel)];
stats.cat_speed  = [stats.cat_speed;  speeds(cat_sel)];
stats.grow_speed = [stats.grow_speed; speeds(grow_sel)];
stats.n_g2c = stats.n_g2c + sum(diff(states) > 0);
stats.n_c2g = stats.n_c2g + sum(diff(states) < 0);
end

function s = switch_rate(n_switches, total_time)
% Switching rate estimate with 95% interval from a Gamma(n, 1/total_time).
s.rate  = n_switches/total_time;
s.lower = gaminv(0.025, n_switches, 1/total_time);
s.upper = gaminv(0.975, n_switches, 1/total_time);
end
