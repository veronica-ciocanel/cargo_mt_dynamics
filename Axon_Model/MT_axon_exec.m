%% Axon MT dynamics code for 2027 BMB paper
% Uses parameterization procedure found in BMB paper
% (see https://arxiv.org/abs/2310.13666)

%close all
%clear
addpath('functions')

%% User flags for output
ind_fig   = 0;  % 1 if saving video of the evolution of the MT through time
plotfigs  = 1;  % 1 if plotting figs for MT length, fluor., switching, etc., 0 if not
save_data = 0;  % 1 if saving data from this simulation run

cmin    = [238/255 130/255 238/255];  % magenta/purple: minus end
cplus   = [21/255 244/255 238/255];   % light blue: plus end

%% Scenario selection
simulation_set = 'healthy'; % 'healthy', 'proximal', or 'distal'

switch simulation_set
    case 'healthy'
        N = 100;
        domain_length = 100;
        injury_enabled = 0;
        depoly_time = 0;
        injury_side = 'none';
        periodic_mt_angle = 1;
    case {'proximal','distal'}
        N = 250;
        domain_length = 250;
        injury_enabled = 1;
        periodic_mt_angle = 0;
        injury_zone_width = 100; % microns from the active injury boundary
        depoly_time = 60; % minutes
        if strcmp(simulation_set,'proximal')
            injury_side = 'right';
        else
            injury_side = 'left';
        end
    otherwise
        error('MT_axon_exec:UnknownSimulationSet', ...
            'Unknown simulation_set "%s". Choose healthy, proximal, or distal.', ...
            simulation_set);
end

if injury_enabled && (injury_zone_width <= 0 || injury_zone_width > domain_length)
    error('MT_axon_exec:InvalidInjuryZoneWidth', ...
        'injury_zone_width must be positive and no greater than domain_length.');
end

if strcmp(injury_side,'right')
    depoly_cut_x = domain_length - injury_zone_width;
elseif strcmp(injury_side,'left')
    depoly_cut_x = injury_zone_width;
else
    depoly_cut_x = NaN;
end


%% Optional behavior switches
% Initial orientation: all MTs parallel or a random angle per MT.
initial_angle_mode = 'all_parallel'; % 'all_parallel' or 'random'

% Angle after catastrophe: 'random', 'nearest_mt', or 'retain'.
angle_after_catastrophe = 'nearest_mt';
if ~any(strcmp(angle_after_catastrophe,{'random','nearest_mt','retain'}))
    error('MT_axon_exec:UnknownPostCatastropheAngleMode', ...
        'Unknown angle_after_catastrophe "%s". Choose random, nearest_mt, or retain.', ...
        angle_after_catastrophe);
end
%parameters for selecting angle from nearest MT
kappahalfmax = 5; %half maximal value of kappa function for VMF dist
kappamedian = 2; %distance corresponding to median of kappa distribution

% Top/bottom boundaries are used in each simulation set.
boundaries_tb = 1;

% Left/right switches default off and the selected injury wall turns on at depoly_time.
boundary_right_on = 0;
boundary_left_on = 0;

% Calcium growth rate effects on or off- all MT
ca_effects = 0;  % 1 if calcium effect on depolymerization is on
% effect of calcium (only applied to plus ends)
if ca_effects == 1 %if on
    ca_events = 9; %effective increase on number of events - divides the mean time in growth
    ca_rate = 1; % effective increase of catastrophe speed - multiplies plus end cat speed
else %if not on
    ca_events = 1;
    ca_rate = 1;
end

ca_time_on  = 120; %calcium turned on time
ca_time_off = 180; %calcium off time

%% Shared model parameters
L_star = 20;     % microns           - desired steady state
L_0    = L_star; % microns           - characteristic length scale for switching
gamma_param = 0.01; % micron^-1 min^-1 - length-dependent catastrophe parameter
T_tot = (L_star/35)*50*N;    % microns           - total amount of tubulin

% Domain parameters
domain_height = 10;
nr_MTs = N;
init_leng        = 15;   % initial lengths of all MTs at initialization (in microns)
period = domain_length;
boundary_right_x = domain_length;
boundary_left_x = 0;
boundary_top = domain_height;
boundary_bottom = 0;

% Time information: We perform tau leaping stepsizes of 1 second, which is
% T.
%   tmax - end of the simulation (minutes)
%   T_fluor - fluorescent time (minutes)

T       = 1/60; % minutes, i.e. 1 second
tmax    = 2*60; % minutes % 2 hours to steady-state
burnin = 60; %must be smaller than total time, used for some calculations

angle_burnin = burnin; % minutes before changing angles after catastrophe

%% growth parameters
set_growth_parameters
% Polymerization rate should depend on available tubulin

MM_term = 1; % 1- true, 0- false
km = Fp5; % Tubulin saturation "concentration".

% Tubulin delay
waitincrement = 0; %this is in seconds
waitingtime   = waitincrement*T; % this is in minutes!!!

% Tubulin limited parameters
%  1.  Total tubulin in the system: some tub_param times initial amount of
%  tubulin present
%  2. Have total concentration of tubulin be fixed, 24 mu*M

limited_polydepoly =  1;   %1 true, 0 false
tub_param_vec =  T_tot/N; %this will be tub_param*nr_MTs*init_leng


xmin             = domain_length*rand(nr_MTs,1);
ymin             = domain_height*rand(nr_MTs,1);
switch initial_angle_mode
    case 'random'
        MTangle = 360*rand(nr_MTs,1)-180;
    case 'all_parallel'
        MTangle = zeros(nr_MTs,1);
    otherwise
        error('MT_axon_exec:UnknownInitialAngleMode', ...
            'Unknown initial_angle_mode "%s". Choose all_parallel or random.', ...
            initial_angle_mode);
end
mtangle_track    = MTangle;
xplus            = xmin + init_leng.*cosd(MTangle);
yplus            = ymin + init_leng.*sind(MTangle);

enter_stateminus = randi(2,1,nr_MTs); % 1: growth or 2: catastrophe
enter_stateplus  = randi(2,1,nr_MTs);
exit_stateminus  = enter_stateminus;
exit_stateplus   = enter_stateplus;
mt               = [xmin, xplus];
mt_x             = [xmin, xplus];
mt_y             = [ymin, yplus];


% Length dependent catastrophe
gamma_var  = gamma_param;

tub_param = tub_param_vec;

max_tubulin = tub_param*N; %init_leng*nr_MTs; %initial tubulin is inital length*number mts

%length of MT after death
seed_leng = 0; 

%completely catastrophed MTs history
cathistory = zeros(nr_MTs,1);

%time vector
timevec = 0:T:tmax;
s_test_2D = zeros(1,length(timevec));

sum_Q = zeros(2);
for i = 1:nr_MTs
    r_i = [(xplus(i)-xmin(i))/init_leng; (yplus(i)-ymin(i))/init_leng];
    sum_Q = sum_Q + r_i*r_i';
end
Q_2D = 2.*(1/nr_MTs).*sum_Q-eye(2);
s_test_2D(1) = sqrt(Q_2D(1,1)^2+Q_2D(1,2)^2);

% Determine when the special case of complete death before
% growth happens
catastrophe_beforeTgrow = 0;
catastrophe_beforeTgrow_time = [];

% Distance to closest MT after complete cat
closest_distance_rec = [];

%set up matrix of enter/exit states to extract switching number

exit_stateminus_time = zeros(length(timevec), nr_MTs);
exit_stateminus_time(1,:) = exit_stateminus;
exit_stateplus_time = zeros(length(timevec), nr_MTs);
exit_stateplus_time(1,:) = exit_stateplus;

% how many plus ends are in growth phase
pi_g = zeros(length(timevec),1);
pi_g(1) = length(find(exit_stateplus==1));

%set up matrices to determine lifespan of MT
% mature MT = MTs of at least 1 micron in length
mt_lifespan = cell(nr_MTs,1);
mt_lifespan_index = cell(nr_MTs,1);
mt_lifespan_mature = cell(nr_MTs,1);

for i = 1:length(mt_lifespan)

    mt_lifespan_old = mt_lifespan{i};
    mt_lifespan_index_old = mt_lifespan_index{i};
    mt_lifespan_mature_old = mt_lifespan_mature{i};

    mt_lifespan{i} = [mt_lifespan_old; 0];
    mt_lifespan_index{i} = [mt_lifespan_index_old; 0];
    mt_lifespan_mature{i} = [mt_lifespan_mature_old; 0];
end

%initialize polarity counter
plus_end_out_count = zeros(1, length(timevec));
minus_end_out_count = zeros(1, length(timevec));

%initialize death count, microtubule length, tubulin in
%microtubule and free tubulin
death_count = zeros(nr_MTs, length(timevec));
death_counter = 0; % counter for deaths

leng_mt      = zeros(nr_MTs,length(timevec));
leng_mt(:,1) = init_leng.*ones(nr_MTs,1); % MT length

tub_mt      = zeros(nr_MTs,length(timevec));
tub_mt(:,1) = init_leng.*ones(nr_MTs,1); % Tubulin in MT
tub_free = zeros(1,length(timevec));
tub_free_before_grow = zeros(1,length(timevec));
tub_unavailable= tub_free;
enter_freetub = max_tubulin - sum(tub_mt(:,1));

catastrophe_count = zeros(nr_MTs, length(timevec));
catastrophe_event = zeros(nr_MTs, length(timevec));


distminusvec_cat_mat = zeros(nr_MTs,length(timevec));
distplusvec_cat_mat = distminusvec_cat_mat;

distminusvec_grow_mat = zeros(nr_MTs,length(timevec));
distplusvec_grow_mat = distminusvec_cat_mat;

%Calculate b for the length-dependent catastrophe rate:
%1/mean_growth_plus = b + gamma*char_length

% Note: b_plus,b_minus can be negative
b_plus = rate_cat_plus - gamma_var*char_length;

b_minus = rate_cat_minus - gamma_var*char_length;
if b_minus < 0
    b_minus = 0;
end

%% Dynamics of MT ends
t = 0;
exit_stateminus_temp  = exit_stateminus;
exit_stateplus_temp   = exit_stateplus;

% Vector for distribution of tubulin
distplusvec = zeros(nr_MTs,1);
distminusvec = zeros(nr_MTs,1);

clst_name = sprintf(['%s_%s_boundaryTB-%d_cat_angle-%s'], ...
    date, simulation_set, boundaries_tb,angle_after_catastrophe);
videoname = strcat(clst_name,'.mp4');
if ind_fig ==1
    writerObj = VideoWriter(videoname,'MPEG-4');
    ntimes = 60;
    writerObj.FrameRate = 5;
    open(writerObj);
    F(ntimes) = struct('cdata',[],'colormap',[]);
    hFig = figure('Renderer', 'zbuffer');
    clf;

end

exit_freetub_aftercat = 0;

%%% Time loop
for ind = 1:length(timevec)-1
    %disp(t)
    t = t+1;
    enter_freetub_old= enter_freetub;
    exit_freetub = enter_freetub;
    leng_mt_temp = leng_mt(:,t);  %mt(:,2)-mt(:,1);

    % Rates

    rate_growth_plus  = 1/mean_cat_plus;
    rate_growth_minus = 1/mean_cat_minus;

    if gamma_var ~=0
        rate_cat_plus_vec = max(lambda_min, b_plus + gamma_var*leng_mt_temp);
        rate_cat_minus_vec = max(lambda_min, b_minus + gamma_var*leng_mt_temp);
    else
        rate_cat_plus_vec = ones(size(leng_mt_temp))*rate_cat_plus;
        rate_cat_minus_vec = ones(size(leng_mt_temp))*rate_cat_minus;
    end


    mean_growth_plus_vec = 1./rate_cat_plus_vec;
    mean_growth_minus_vec = 1./rate_cat_minus_vec;

    % calcium effects
    if timevec(t)>=ca_time_on && timevec(t)<=ca_time_off
        mean_growth_plus_vec = mean_growth_plus_vec/ca_events;
        %mean_growth_minus_vec = mean_growth_minus_vec/ca_events;
    end
    if timevec(t)==ca_time_on  % >= and <= for growth, == for cat
        catplus = catplus*ca_rate;
        %mean_cat_plus = mean_cat_plus*ca_events;
    end
    if timevec(t)==ca_time_off
        catplus = catplus/ca_rate;
        %mean_cat_plus = mean_cat_plus/ca_events;
    end

    tau_grow_plus_vec  = exprnd(mean_growth_plus_vec);  % time in growth at plus end
    tau_cat_plus_vec   = exprnd(ones(size(mean_growth_plus_vec))*mean_cat_plus);     % time in catastrophe at plus end
    tau_grow_minus_vec = exprnd(mean_growth_minus_vec); % time in growth at minus end
    tau_cat_minus_vec  = exprnd(ones(size(mean_growth_plus_vec))*mean_cat_minus);    % time in catastrophe at minus end


    catastrophe_event(tau_grow_plus_vec<T,t) = 1;


    % 3/31/22 - want to distribute tubulin equally, rather than one at
    % a time. Therefore, we first catastrophe to add more units to the
    % tubulin pool and then we equally distribute tubulin. Note, we
    % should count how many times a MT catastrophes to zero
    %
    %             |------------>
    %          -   ------------------> +
    %                       <---------|
    %
    % Order of catastrophes
    %    1. MT ends that enter in catastrophe and catastrophe
    %    the entire time step, T
    %        *** Check if MT catastrophes to zero length ***
    %
    %   2. MT ends that enter in growth and catastrophes at
    %   some point during time step T
    %        a. Enters g, c, exits g
    %        b. Enters g, exits c

    %   3. MT ends that enter in catastrohpe and exits in
    %   growth
    %        a. Enters g, c, exits g
    %        b. Enters g, exits c


    % First: complete catastrophe events

    entercat_plusend = find(enter_stateplus == 2);
    entercat_minusend = find(enter_stateminus == 2);
    enterc_exitc_plusend = intersect(find(tau_cat_plus_vec>T),find( enter_stateplus==2)); %exits in cat
    enterc_exitc_minusend = intersect(find(tau_cat_minus_vec>T),find( enter_stateminus==2)); %exits in cat


    % Minus + Plus end: find distance that MT catastrophes in time unit
    delta_sim = 0.001;
    distplus_temp_ec_ec  = -catplus*T; %
    distminus_temp_ec_ec = -catminus*T; %-catminus*T;
    %distplus_temp_ec_ec = -delta_sim*poissrnd(catplus*T/delta_sim,1); %
    %distminus_temp_ec_ec = -delta_sim*poissrnd(catminus*T/delta_sim,1); %-catminus*T;

    % Plus end, enters in growth: catastrophe the MTs that catastrophe and grow in time
    % unit

    entergrowth_plusend = find(enter_stateplus==1);
    enterg_exitg_plusend = intersect(find(tau_grow_plus_vec>T),find( enter_stateplus==1)); %exits in growth

    % Plus end find MTs that catastrophe for part of time unit
    enterg_exitc_plusend_temp = intersect(find(tau_grow_plus_vec+...
        tau_cat_plus_vec >T), find(tau_grow_plus_vec<T)); % exits in catastrophe
    enterg_exitc_plusend = intersect(enterg_exitc_plusend_temp, find(enter_stateplus==1));
    enterg_c_exitg_plusend_temp = intersect(find(tau_grow_plus_vec<T),find(tau_grow_plus_vec + tau_cat_plus_vec < T));
    enterg_c_exitg_plusend = intersect(enterg_c_exitg_plusend_temp, find(enter_stateplus==1));%enters g, c, then exits in growth




    % Plus end: find distance that MT catastrophes in time unit
    distplus_temp_egec = -catplus*(T - tau_grow_plus_vec(enterg_exitc_plusend));
    distplus_temp_eg_c_eg = -catplus*tau_cat_plus_vec(enterg_c_exitg_plusend);


    %%%%%%%%%%%%%%
    % Minus end, enters in growth: catastrophe the MTs that catastrophe and grow in time
    % unit

    entergrowth_minusend = find(enter_stateminus==1);
    enterg_exitg_minusend = intersect(find(tau_grow_minus_vec>T),find( enter_stateminus==1)); %exits in growth

    % minus end find MTs that catastrophe for part of time unit
    enterg_exitc_minusend_temp = intersect(find(tau_grow_minus_vec+...
        tau_cat_minus_vec >T), find(tau_grow_minus_vec<T)); % exits in catastrophe
    enterg_exitc_minusend = intersect(enterg_exitc_minusend_temp, find(enter_stateminus==1));
    enterg_c_exitg_minusend_temp = intersect(find(tau_grow_minus_vec<T),find(tau_grow_minus_vec + tau_cat_minus_vec < T));
    enterg_c_exitg_minusend = intersect(enterg_c_exitg_minusend_temp, find(enter_stateminus==1));%enters g, c, then exits in growth



    % minus end: find distance that MT catastrophes in time unit
    distminus_temp_egec = -catminus*(T - tau_grow_minus_vec(enterg_exitc_minusend));
    distminus_temp_eg_c_eg = -catminus*tau_grow_minus_vec(enterg_c_exitg_minusend);


    %%%%%%%%%%%%%%
    % Plus end, enters in catastrophe: catastrophe the MTs that catastrophe and grow in time
    % unit

    %indices for the cases
    %egeg_egec_egceg_plus = [enterg_exitg_plusend, enterg_exitc_plusend, enterg_c_exitg_plusend];
    enterc_exitg_plus =  intersect(find(tau_cat_plus_vec<T), find(enter_stateplus==2));
    %find indices for enters catastrophe, exits growth;


    distplus_temp_ec_eg = -catplus*tau_cat_plus_vec(enterc_exitg_plus);



    %%%%%%%%%%%%%%
    % Minus end, enters in catastrophe: catastrophe the MTs that catastrophe and grow in time
    % unit

    %indices for the cases
    % egeg_egec_egceg_minus = [enterg_exitg_minusend', enterg_exitc_minusend, enterg_c_exitg_minusend];
    enterc_exitg_minus = intersect(find(tau_cat_minus_vec<T), find(enter_stateminus==2));
    %find indices for enters catastrophe, exits growth;


    distminus_temp_ec_eg = -catminus*tau_cat_minus_vec(enterc_exitg_minus);


    % Update distplus/minus vectors with new distances

    distminusvec_temp= zeros(size(distminusvec));
    distplusvec_temp = zeros(size(distplusvec));

    distminusvec_temp(enterc_exitg_minus) = distminus_temp_ec_eg;
    distminusvec_temp(enterg_exitc_minusend) = distminus_temp_egec;
    distminusvec_temp(enterg_c_exitg_minusend) = distminus_temp_eg_c_eg;
    distminusvec_temp(enterc_exitc_minusend) = distminus_temp_ec_ec;

    distplusvec_temp(enterc_exitc_plusend) = distplus_temp_ec_ec;
    distplusvec_temp(enterc_exitg_plus) = distplus_temp_ec_eg;
    distplusvec_temp(enterg_exitc_plusend) = distplus_temp_egec;
    distplusvec_temp(enterg_c_exitg_plusend) = distplus_temp_eg_c_eg;

    %%%% Put catastrophe tubulin back into pool
    if limited_polydepoly == 1
        exit_freetub_aftercat = exit_freetub_aftercat - sum(distplusvec_temp + distminusvec_temp);
    end
    exit_freetub_partialcat = sum(distplusvec_temp + distminusvec_temp);

    %%%% Adjust lengths of MTs after catastrophe

    %xmin(:,t+1)  = xmin(:,t)  - distminusvec_temp;
    %xplus(:,t+1) = xplus(:,t) + distplusvec_temp;

    %new method - uses angle
    xmin(:,t+1)  = xmin(:,t)  - distminusvec_temp.*cosd(MTangle);
    xplus(:,t+1) = xplus(:,t) + distplusvec_temp.*cosd(MTangle);
    ymin(:,t+1)  = ymin(:,t)  - distminusvec_temp.*sind(MTangle);
    yplus(:,t+1) = yplus(:,t) + distplusvec_temp.*sind(MTangle);

    distminusvec_cat = distminusvec_temp;
    distplusvec_cat = distplusvec_temp;

    distminusvec_cat_mat(:,t+1) = distminusvec_cat;
    distplusvec_cat_mat(:,t+1) = distplusvec_cat;

    leng_mt(:,t+1) = vecnorm([xplus(:,t+1),yplus(:,t+1)]-[xmin(:,t+1),ymin(:,t+1)],2,2);
    tub_mt(:,t+1) = leng_mt(:,t+1);

    %%%% Find if these catastrophe events resulted in a
    %%%% vanished MT

    %completecat = find(leng_mt(:,t+1) < 0);
    completecat = find(leng_mt(:,t)<-(distminusvec_cat+distplusvec_cat));

    catastrophe_count(completecat,t) = ones(length(completecat),1);

    % Apply the configured injury at depoly_time.
    if injury_enabled == 1
        if timevec(t) == depoly_time
            if strcmp(injury_side,'left')
                boundary_left_on = 1;
            else
                boundary_right_on = 1;
            end
            warning('MT_axon_exec:AxotomyBoundaryEnabled', ...
                'Axotomy enabled the %s boundary at simulation time %.6g min.', ...
                injury_side,timevec(t));
            if strcmp(injury_side,'left')
                depoly_mt = find(xmin(:,t+1)<depoly_cut_x);
            else
                depoly_mt = find(xplus(:,t+1)>depoly_cut_x);
            end
            %current_lengths = vecnorm([xplus(:,t+1),yplus(:,t+1)]-[xmin(:,t+1),ymin(:,t+1)],2,2);
            %exit_freetub = exit_freetub + sum(current_lengths(depoly_mt))-seed_leng*length(depoly_mt);
            completecat = unique([completecat;depoly_mt]);
        end
    end

    % reseed complete catastrophes
    xmin(completecat,t+1) = domain_length*rand(length(completecat),1);
    ymin(completecat,t+1) = domain_height*rand(length(completecat),1);

    % Apply the configured post-catastrophe angle behavior after burn-in.
    if t*T >= angle_burnin && strcmp(angle_after_catastrophe,'random')
        MTangle(completecat) = 360*rand(length(completecat),1)-180;
    elseif t*T >= angle_burnin && strcmp(angle_after_catastrophe,'nearest_mt')
        if ~isempty(completecat)
            noncat = setdiff([1:1:nr_MTs],completecat);
            noncat_MTs = [xmin(noncat,t+1),ymin(noncat,t+1),xplus(noncat,t+1),yplus(noncat,t+1)];
            noncat_angles = MTangle(noncat);
            if periodic_mt_angle ==1
                [periodic_noncat_MTs,periodic_angles,~,~] = adjust_MTs_period(noncat_MTs,noncat_angles,period);
                MTs_use = periodic_noncat_MTs;
                angles_use = periodic_angles;
            else
                MTs_use = noncat_MTs;
                angles_use = noncat_angles;
            end
            new_nuc = [xmin(completecat,t+1),ymin(completecat,t+1)];
            [closest_MT_index, closest_distance] =  closest_MT(MTs_use,new_nuc);

            closest_distance_rec = [closest_distance_rec;closest_distance];

            clear MT_dir
            for int_cat = 1:length(completecat)
                % %kappa 0 is random, 50 used for uniform previously in PDE code
                % % try kappa range from 0 to 50
                %dir = [cosd(MTangle(translated_closest_MT(int_cat)));sind(MTangle(translated_closest_MT(int_cat)))];
                %kappa = -kappahalfmax*tanh((closest_distance(int_cat))-kappamedian)+kappahalfmax;
                %MT_dir(:,int_cat) = randvonMisesFisherm(2,1,kappa,dir);
                dir = [cosd(angles_use(closest_MT_index(int_cat)));sind(angles_use(closest_MT_index(int_cat)))];
                kappa = -kappahalfmax*tanh((closest_distance(int_cat))-kappamedian)+kappahalfmax;
                MT_dir(:,int_cat) = randvonMisesFisherm(2,1,kappa,dir);
            end
            MTangle_temp = atand(MT_dir(2,:)./MT_dir(1,:));
            MTangle_temp(find(MT_dir(1,:)<0))=  MTangle_temp(find(MT_dir(1,:)<0))+180;
            MTangle_temp = mod(MTangle_temp+180,360)-180;

            MTangle(completecat) = MTangle_temp;

        end
    end
    %step three: plus end
    xplus(completecat,t+1) = xmin(completecat,t+1) + seed_leng.*cosd(MTangle(completecat));
    yplus(completecat,t+1) = ymin(completecat,t+1) + seed_leng.*sind(MTangle(completecat));

    %correct for MTs that completely catastrophed
    if limited_polydepoly == 1
        tub_mt(completecat,t+1) = 0;
        exit_freetub_aftercat = exit_freetub_aftercat + sum(distplusvec_temp(completecat) + distminusvec_temp(completecat))+ sum(leng_mt(completecat,t));
    end
    leng_mt(completecat,t+1) = 0;
    exit_freetub_completecat = sum(abs(leng_mt(completecat,t)));


    mt(completecat,:)        = [xmin(completecat,t+1), xplus(completecat,t+1)];
    mt_x(completecat,:)        = [xmin(completecat,t+1), xplus(completecat,t+1)];
    mt_y(completecat,:)        = [ymin(completecat,t+1), yplus(completecat,t+1)];


    if norm(exit_freetub+exit_freetub_aftercat - (max_tubulin - sum(tub_mt(:,t+1)))) > 1e-6 && limited_polydepoly == 1
        error('MT_axon_exec:TubulinBalance', ...
            'Tubulin balance error after MT reseeding: %.6g.', ...
            norm(exit_freetub+exit_freetub_aftercat - (max_tubulin - sum(tub_mt(:,t+1)))));
    end


    % Re-initialize entering state at both ends for MT re-seeding
    % 3/23/22: assume that state of MT is seeded to be in growth
    %
    enter_stateminus(completecat) = 1;%randi(2,1);
    enter_stateplus(completecat)  = 1;%randi(2,1);

    %tub_free(completecat,t+1) = exit_freetub;
    enter_freetub = exit_freetub;

    %count how many times this happens

    catastrophe_beforeTgrow = catastrophe_beforeTgrow +  length(completecat);
    if length(completecat)>0
        catastrophe_beforeTgrow_time = [catastrophe_beforeTgrow_time, t];
    end


    %don't want to double count/over count complete catastrophe
    testb = distplusvec_temp;
    testa= distminusvec_temp;

    if limited_polydepoly == 1

        %% Tubulin delay
        notub_mov = exp(-1/waitingtime*T); %probability that unavailable tubulin does not become available
        % Note: waitincrement and T must be in seconds
        exit_freetub = exit_freetub + exit_freetub_aftercat*(1-notub_mov);
        exit_freetub_aftercat = exit_freetub_aftercat - exit_freetub_aftercat*(1-notub_mov);
    end


    %% Old version of tubulin a: This was nonMarkovian
    % Removed July 31, 2022

    %  if mod(timevec(ind),waitingtime) ==0
    %    exit_freetub = exit_freetub + exit_freetub_aftercat;
    %     exit_freetub_aftercat = 0;
    % end

    %%%%%%%%%%%%%%%%%%% Growth phase %%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%
    % Plus end growth
    %
    %

    distplus_temp_eg_eg = gplus*T; %tau_grow_plus_vec(enterg_exitg_plusend);
    distplus_temp_egec = gplus*tau_grow_plus_vec(enterg_exitc_plusend);
    distplus_temp_eg_c_eg = gplus*(T-tau_cat_plus_vec(enterg_c_exitg_plusend));
    distplus_temp_ec_eg = gplus*(T- tau_cat_plus_vec(enterc_exitg_plus));

    %%%%%
    % Minus end growth
    %

    distminus_temp_eg_eg = gminus*T; %tau_grow_minus_vec(enterg_exitg_minusend);
    distminus_temp_egec = gminus*tau_grow_minus_vec(enterg_exitc_minusend);
    distminus_temp_eg_c_eg = gminus*(T-tau_cat_minus_vec(enterg_c_exitg_minusend));
    distminus_temp_ec_eg = gminus*(T- tau_cat_minus_vec(enterc_exitg_minus));


    distminusvec_temp= zeros(size(distminusvec));
    distplusvec_temp = zeros(size(distplusvec));

    distminusvec_temp(enterg_exitg_minusend) = distminus_temp_eg_eg;
    distminusvec_temp(enterc_exitg_minus) = distminus_temp_ec_eg;
    distminusvec_temp(enterg_exitc_minusend) = distminus_temp_egec;
    distminusvec_temp(enterg_c_exitg_minusend) = distminus_temp_eg_c_eg;

    distplusvec_temp(enterg_exitg_plusend) = distplus_temp_eg_eg;
    distplusvec_temp(enterc_exitg_plus) = distplus_temp_ec_eg;
    distplusvec_temp(enterg_exitc_plusend) = distplus_temp_egec;
    distplusvec_temp(enterg_c_exitg_plusend) = distplus_temp_eg_c_eg;


    %don't want to double count/over count complete catastrophe
    distplusvec_temp(completecat) = 0;
    distminusvec_temp(completecat) = 0;

    %%%%%%%%%%% State assignment
    exitstate_minusvec = zeros(size(distminusvec));
    exitstate_plusvec = zeros(size(distminusvec));

    exitstate_minusvec(enterg_exitg_minusend) = 1;
    exitstate_minusvec(enterc_exitg_minus) = 1;
    exitstate_minusvec(enterg_exitc_minusend) = 2;
    exitstate_minusvec(enterg_c_exitg_minusend) = 1;
    exitstate_minusvec(enterc_exitc_minusend) = 2;
    exitstate_plusvec(enterg_exitg_plusend) = 1;
    exitstate_plusvec(enterc_exitg_plus) = 1;
    exitstate_plusvec(enterg_exitc_plusend) = 2;
    exitstate_plusvec(enterg_c_exitg_plusend) = 1;
    exitstate_plusvec(enterc_exitc_plusend) = 2;

    %set complete catastrophe MTs to growth state - new 2/6/24
    exitstate_minusvec(completecat) = 1;
    exitstate_plusvec(completecat) = 1;


    if limited_polydepoly == 1
        % Effective speed is Michaelis Menten like, and
        % depends on exit_freetub
        if MM_term
            distminusvec_temp = exit_freetub./(km + exit_freetub).*distminusvec_temp;
            distplusvec_temp  = exit_freetub./(km + exit_freetub).*distplusvec_temp;

        end

        if sum(distminusvec_temp + distplusvec_temp) > exit_freetub
            %if the growth distance is greater than the available tubulin

           %take total growth and EVENLY distribute tubulin
            totalgrowth = sum(distminusvec_temp + distplusvec_temp);
            fraction_plus = distplusvec_temp./totalgrowth;
            fraction_minus = distminusvec_temp./totalgrowth;

            distplusvec_new = fraction_plus*exit_freetub;
            distminusvec_new =fraction_minus*exit_freetub;

            distplusvec_temp = distplusvec_new;
            distminusvec_temp = distminusvec_new;

        end
    end

    % Update parameters
    distplusvec = distplusvec_temp;
    distminusvec = distminusvec_temp;

    distminusvec_grow_mat(:,t+1) = distminusvec;
    distplusvec_grow_mat(:,t+1) = distplusvec;

    exit_freetub_before_grow = exit_freetub;
    tub_free_before_grow(t+1) = exit_freetub_before_grow;
    exit_freetub = exit_freetub - sum(distplusvec+distminusvec);
    exit_freetub_grow = sum(distplusvec + distminusvec);

    freetub_loop = exit_freetub_grow + exit_freetub_partialcat +...
        exit_freetub_completecat;

    if exit_freetub<eps
        exit_freetub = 0;
    end

    % update positions based on growth
    %old version
    %xmin(:,t+1)  = xmin(:,t+1)  - distminusvec;
    %xplus(:,t+1) = xplus(:,t+1) + distplusvec;
    %new version with angle
    xmin(:,t+1)  = xmin(:,t+1)  - distminusvec.*cosd(MTangle);
    xplus(:,t+1) = xplus(:,t+1) + distplusvec.*cosd(MTangle);
    ymin(:,t+1)  = ymin(:,t+1)  - distminusvec.*sind(MTangle);
    yplus(:,t+1) = yplus(:,t+1) + distplusvec.*sind(MTangle);

    plus_end_out = find(abs(MTangle)<=90);
    min_end_out = find(abs(MTangle)>90);
    polarity_indicator = ones(nr_MTs,1);
    polarity_indicator(min_end_out) = -1*polarity_indicator(min_end_out);
    leng_mt_temp = vecnorm([xplus(:,t+1),yplus(:,t+1)]-[xmin(:,t+1),ymin(:,t+1)],2,2);

    plus_end_out_count(1,t+1) = length(plus_end_out);
    minus_end_out_count(1,t+1) = length(min_end_out);

    if boundary_right_on == 1
        % either end over right boundary
        [xint_rbound, yint_rbound, rboundindices] = lineintersect(xmin(:,t+1),ymin(:,t+1),xplus(:,t+1),yplus(:,t+1),boundary_right_x*ones(nr_MTs,1),-100*ones(nr_MTs,1),boundary_right_x*ones(nr_MTs,1),100*ones(nr_MTs,1));
        [rboundindices_plus,rint_plus_indices,~]  = intersect(rboundindices, plus_end_out);
        [rboundindices_min,rint_min_indices,~] = intersect(rboundindices, min_end_out);

        %adjust plus over right boundary
        tub_over_rhs_plus = vecnorm([xplus(rboundindices_plus,t+1),yplus(rboundindices_plus,t+1)]-[xint_rbound(rint_plus_indices),yint_rbound(rint_plus_indices)],2,2);
        xplus(rboundindices_plus,t+1) = xint_rbound(rint_plus_indices);
        yplus(rboundindices_plus,t+1) = yint_rbound(rint_plus_indices);
        xmin(rboundindices_plus,t+1)  = xmin(rboundindices_plus,t+1)  - tub_over_rhs_plus.*cosd(MTangle(rboundindices_plus));
        ymin(rboundindices_plus,t+1) = ymin(rboundindices_plus,t+1) - tub_over_rhs_plus.*sind(MTangle(rboundindices_plus));

        %adjust minus over right boundary
        tub_over_rhs_min = vecnorm([xmin(rboundindices_min,t+1),ymin(rboundindices_min,t+1)]-[xint_rbound(rint_min_indices),yint_rbound(rint_min_indices)],2,2);
        xmin(rboundindices_min,t+1) = xint_rbound(rint_min_indices);
        ymin(rboundindices_min,t+1) = yint_rbound(rint_min_indices);
        xplus(rboundindices_min,t+1)  = xplus(rboundindices_min,t+1)  + tub_over_rhs_min.*cosd(MTangle(rboundindices_min));
        yplus(rboundindices_min,t+1) = yplus(rboundindices_min,t+1) + tub_over_rhs_min.*sind(MTangle(rboundindices_min));
    end

    if boundary_left_on == 1
        %either end over left boundary
        [xint_lbound, yint_lbound, lboundindices] = lineintersect(xmin(:,t+1),ymin(:,t+1),xplus(:,t+1),yplus(:,t+1),boundary_left_x*ones(nr_MTs,1),-100*ones(nr_MTs,1),boundary_left_x*ones(nr_MTs,1),100*ones(nr_MTs,1));
        [lboundindices_min,lint_min_indices,~] = intersect(lboundindices, plus_end_out);
        [lboundindices_plus,lint_plus_indices,~] = intersect(lboundindices, min_end_out);

        %adjust plus over left boundary
        tub_over_lhs_plus = vecnorm([xplus(lboundindices_plus,t+1),yplus(lboundindices_plus,t+1)]-[xint_lbound(lint_plus_indices),yint_lbound(lint_plus_indices)],2,2);
        xplus(lboundindices_plus,t+1) = xint_lbound(lint_plus_indices);
        yplus(lboundindices_plus,t+1) = yint_lbound(lint_plus_indices);
        xmin(lboundindices_plus,t+1)  = xmin(lboundindices_plus,t+1)  - tub_over_lhs_plus.*cosd(MTangle(lboundindices_plus));
        ymin(lboundindices_plus,t+1) = ymin(lboundindices_plus,t+1) - tub_over_lhs_plus.*sind(MTangle(lboundindices_plus));

        %adjust min over left boundary
        tub_over_lhs_min = vecnorm([xmin(lboundindices_min,t+1),ymin(lboundindices_min,t+1)]-[xint_lbound(lint_min_indices),yint_lbound(lint_min_indices)],2,2);
        xmin(lboundindices_min,t+1) = xint_lbound(lint_min_indices);
        ymin(lboundindices_min,t+1) = yint_lbound(lint_min_indices);
        xplus(lboundindices_min,t+1)  = xplus(lboundindices_min,t+1)  + tub_over_lhs_min.*cosd(MTangle(lboundindices_min));
        yplus(lboundindices_min,t+1) = yplus(lboundindices_min,t+1) + tub_over_lhs_min.*sind(MTangle(lboundindices_min));
    end
    if boundaries_tb ==1
        %% Adjust angle for growth over top/bottom boundaries
        %plus end over top boundary (works for plus or minus end out)
        plus_over_top = find(yplus(:,t+1)>boundary_top);
        [~,plus_over_min_out,~] = intersect(plus_over_top,min_end_out);
        x_new = polarity_indicator(plus_over_top).*sqrt(leng_mt_temp(plus_over_top).^2 - (boundary_top*ones(length(plus_over_top),1)-ymin(plus_over_top,t+1)).^2) + xmin(plus_over_top,t+1);
        angle_new = atand((boundary_top*ones(length(plus_over_top),1)- ymin(plus_over_top,t+1))./(x_new-xmin(plus_over_top,t+1)));
        angle_new(plus_over_min_out) = 180+angle_new(plus_over_min_out);

        yplus(plus_over_top,t+1) = boundary_top*ones(length(plus_over_top),1);
        xplus(plus_over_top,t+1) = x_new;
        MTangle(plus_over_top) = mod(angle_new+180,360)-180;

        %minus end over top boundary (works for plus or minus end out)
        min_over_top = find(ymin(:,t+1)>boundary_top);
        [~,min_over_min_out,~] = intersect(min_over_top,min_end_out);
        x_new = -1*polarity_indicator(min_over_top).*sqrt(leng_mt_temp(min_over_top).^2 - (boundary_top*ones(length(min_over_top),1)-yplus(min_over_top,t+1)).^2) + xplus(min_over_top,t+1);
        angle_new = atand((boundary_top*ones(length(min_over_top),1)- yplus(min_over_top,t+1))./(x_new-xplus(min_over_top,t+1)));
        angle_new(min_over_min_out) = 180+angle_new(min_over_min_out);

        ymin(min_over_top,t+1) = boundary_top*ones(length(min_over_top),1);
        xmin(min_over_top,t+1) = x_new;
        MTangle(min_over_top) = mod(angle_new+180,360)-180;

        %plus end under bottom boundary (works for plus or minus end out)
        plus_under_bot = find(yplus(:,t+1)<boundary_bottom);
        [~,plus_under_min_out,~] = intersect(plus_under_bot,min_end_out);
        x_new = polarity_indicator(plus_under_bot).*sqrt(leng_mt_temp(plus_under_bot).^2 - (boundary_bottom*ones(length(plus_under_bot),1)-ymin(plus_under_bot,t+1)).^2) + xmin(plus_under_bot,t+1);
        angle_new = atand((boundary_bottom*ones(length(plus_under_bot),1)- ymin(plus_under_bot,t+1))./(x_new-xmin(plus_under_bot,t+1)));
        angle_new(plus_under_min_out) = 180+angle_new(plus_under_min_out);

        yplus(plus_under_bot,t+1) = boundary_bottom*ones(length(plus_under_bot),1);
        xplus(plus_under_bot,t+1) = x_new;
        MTangle(plus_under_bot) = mod(angle_new+180,360)-180;

        %minus end under bottom boundary (works for plus or minus end out)
        min_under_bot = find(ymin(:,t+1)<boundary_bottom);
        [~,min_under_min_out,~] = intersect(min_under_bot,min_end_out);
        x_new = -1*polarity_indicator(min_under_bot).*sqrt(leng_mt_temp(min_under_bot).^2 - (boundary_bottom*ones(length(min_under_bot),1)-yplus(min_under_bot,t+1)).^2) + xplus(min_under_bot,t+1);
        angle_new = atand((boundary_bottom*ones(length(min_under_bot),1)- yplus(min_under_bot,t+1))./(x_new-xplus(min_under_bot,t+1)));
        angle_new(min_under_min_out) = 180+angle_new(min_under_min_out);

        ymin(min_under_bot,t+1) = boundary_bottom*ones(length(min_under_bot),1);
        xmin(min_under_bot,t+1) = x_new;
        MTangle(min_under_bot) = mod(angle_new+180,360)-180;
    end
    if boundary_right_on == 1 || boundary_left_on == 1 || boundaries_tb == 1
        %check updates didn't change MT length
        leng_mt_check = vecnorm([xplus(:,t+1),yplus(:,t+1)]-[xmin(:,t+1),ymin(:,t+1)],2,2);
        if norm(leng_mt_check - leng_mt_temp)>1e-6
            error('MT_axon_exec:BoundaryLengthChanged', ...
                'Boundary adjustment changed MT length by %.6g.', ...
                norm(leng_mt_check - leng_mt_temp));
        end
        if sum(MTangle>180)>0 || sum(MTangle<-180)>0
            error('MT_axon_exec:InvalidAngle', ...
                'Boundary adjustment produced an MT angle outside [-180, 180].');
        end

    end

    % Update global MT parameters
    mtangle_track(:,t+1) = MTangle;
    mt(:,:)        = [xmin(:,t+1), xplus(:,t+1)];
    mt_x(:,:)      = [xmin(:,t+1), xplus(:,t+1)];
    mt_y(:,:)      = [ymin(:,t+1), yplus(:,t+1)];
    leng_mt(:,t+1) = vecnorm([xplus(:,t+1),yplus(:,t+1)]-[xmin(:,t+1),ymin(:,t+1)],2,2);
    tub_mt(:,t+1) = leng_mt(:,t+1);
    tub_free(t+1) = exit_freetub;
    tub_unavailable(t+1) = exit_freetub_aftercat;

    % Update entry state and exist status at each MT end
    exit_stateminus = exitstate_minusvec;
    exit_stateplus = exitstate_plusvec;
    enter_stateminus = exitstate_minusvec;
    enter_stateplus  = exitstate_plusvec;

    % Check to see that the free tub, unavailable tub,
    % and tub in mt's add to the max tubulin amount
    if norm(sum(tub_mt(:,t+1))+exit_freetub+exit_freetub_aftercat - max_tubulin) > 1e-6 && limited_polydepoly == 1
        error('MT_axon_exec:TubulinBalance', ...
            'Tubulin balance error at end of time step: %.6g.', ...
            norm(sum(tub_mt(:,t+1))+exit_freetub+exit_freetub_aftercat - max_tubulin));
    end


    enter_freetub = exit_freetub;

    cat_end = find(leng_mt(:,t+1) ==0 & leng_mt(:,t) ~=0);


    if t>=burnin/T
        cathistory(cat_end) = cathistory(cat_end)+1;
        death_count(cat_end,t) = 1;
        death_counter = death_counter+ length(cat_end);
    end

    % If the MT completely catastrophed, store time value into
    % lifepan array. Array length is number of MTs, and each array
    % element is a vector corresponding to the times each MT
    % catastrophed completely.

    for k = 1:length(cat_end)
        i = cat_end(k);
        mt_lifespan_old = mt_lifespan{i};
        mt_lifespan{i} = [mt_lifespan_old; timevec(ind)];

        mt_lifespan_index_old = mt_lifespan_index{i};
        mt_lifespan_index{i} = [mt_lifespan_index_old; ind];

    end

    death_counter = death_counter+ length(cat_end);
    exit_stateminus_time(t+1,:)= exit_stateminus;
    exit_stateplus_time(t+1,:)= exit_stateplus;
    %
    pi_g(t+1) = length(find(exit_stateplus==1));

    sum_Q = zeros(2);
    for i = 1:nr_MTs
        if leng_mt(i,t+1)>1e-6
            r_i = [(mt_x(i,2)-mt_x(i,1))/leng_mt(i,t+1); ...
                (mt_y(i,2)-mt_y(i,1))/leng_mt(i,t+1)];
            sum_Q = sum_Q + r_i*r_i';
        end
    end
    Q_2D = 2.*(1/nr_MTs).*sum_Q-eye(2);
    s_test_2D(1,t+1) = sqrt(Q_2D(1,1)^2+Q_2D(1,2)^2);

    nocat =  find(cathistory == 0);


    if ind_fig == 1 && rem(timevec(t),1) ==0

        plotdelay = 100; %delay for plotting in seconds
        if t>=0 
            figure(1)
            color = linspecer(nr_MTs);
            colororder(color);
            figure(1)
            hold off
            for l = 1:nr_MTs
               plot(mt_x(l,:),mt_y(l,:),'Color','k','linewidth',1); %cmap(1+shift*(l-1),:),'LineWidth',2)
                hold on
                scatter(mt_x(l,1),mt_y(l,1),10,'MarkerEdgeColor',cmin,'MarkerFaceColor',cmin,'Marker','<')
                scatter(mt_x(l,2),mt_y(l,2),10,'MarkerEdgeColor',cplus,'MarkerFaceColor',cplus,'Marker','>')
            end

            if boundary_right_on == 1
                plot([boundary_right_x,boundary_right_x],[boundary_top,boundary_bottom],'k')
            end
            if boundary_left_on == 1
                plot([boundary_left_x,boundary_left_x],[boundary_top,boundary_bottom],'k')
            end
            if boundaries_tb ==1
                plot([boundary_left_x,boundary_right_x],[boundary_top,boundary_top],'k')
                plot([boundary_left_x,boundary_right_x],[boundary_bottom,boundary_bottom],'k')
            end
            if boundary_right_on == 1
                xlim([-10,boundary_right_x+10])
            else
                xlim([-10,210+10])
            end
            ylim([boundary_bottom-25,boundary_top+25])
            title(['time ' num2str(timevec(ind))])
            set(gca,'FontSize',20)
            set(gcf, 'Color', 'w');

            hold off
            if timevec(t)>=50&&timevec(t)<=70
                F(t) = getframe(gcf);
                writeVideo(writerObj,F(t));
            end

        end

    end

end


%Calculate Time to Complete Cat
catastrophe_pre_calcium = catastrophe_count(:,10/T:ca_time_on/T);
catastrophe_post_calcium = catastrophe_count(:,(ca_time_on/T+1):end);
[pre_state,pre_time] = max(catastrophe_pre_calcium, [],2);
[post_state,post_time] = max(catastrophe_post_calcium, [],2);

%sets time for MTs that never catastrophed to 100
pre_time(pre_time == 1&pre_state==0) = 100/T;
post_time(post_time == 1&post_state==0) = 100/T;

%ignores entries that started in catastrophe
adj_pre_time= pre_time(pre_time~=1);
adj_post_time = post_time(post_time~=1);

cat_event_min = zeros(1,tmax);
for h = 0:tmax-1
    cat_event_min(1,h+1) = sum(sum(catastrophe_event(:,h/T+1:(h+1)/T+1)));
end
cat_event_min = cat_event_min/nr_MTs;


if ind_fig ==1
    close(writerObj);
end

%% Save data into Mat file
if save_data == 1
    alignment_param = s_test_2D;
    xmin_track = xmin;
    xplus_track = xplus;
    ymin_track = ymin;
    yplus_track = yplus;
    save([clst_name,'.mat'],'timevec','plus_end_out_count','alignment_param', ...
        'mtangle_track','xmin_track','xplus_track','ymin_track','yplus_track', ...
        'simulation_set','period','periodic_mt_angle')
end

%% Plot results:
if plotfigs
    plotresults_MT_dynamics
end

