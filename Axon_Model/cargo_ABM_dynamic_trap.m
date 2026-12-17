close all; clear
addpath(fullfile(fileparts(mfilename('fullpath')),'functions'));

proximal = 1; % set to 0 for the distal dynamic MT data
if proximal == 1
    cargo_mode = 'proximal';
else
    cargo_mode = 'distal';
end

load('16-Dec-2026_proximal_boundaryTB-1_cat_angle-nearest_mt.mat')

% USER INPUT REQUIRED:
% Run MT_axon_exec.m for the matching proximal or distal scenario. Prepare
% endpoint arrays from axotomy through 10 min post-axotomy,
% sampled once per second, including both endpoints (601 samples total).
% Required array size is numMT-by-601-by-numTrials for each variable.
% Replace these empty placeholders with your generated data.
xmin_postax = xmin_track(:,3600:3600+600,:);
ymin_postax = ymin_track(:,3600:3600+600,:);
xplus_postax = xplus_track(:,3600:3600+600,:);
yplus_postax = yplus_track(:,3600:3600+600,:);

if isempty(xmin_postax) || isempty(ymin_postax) || ...
        isempty(xplus_postax) || isempty(yplus_postax) || ...
        ~isequal(size(xmin_postax), size(ymin_postax), ...
        size(xplus_postax), size(yplus_postax)) || ...
        size(xmin_postax, 2) ~= 601
    error('cargo_ABM_dynamic_trap:MissingMTData', ...
        ['Provide matching MT endpoint arrays with 601 samples from ' ...
        'axotomy through 10 minutes post-axotomy in the USER INPUT block.']);
end


%% code options
post_proc = 1;
save_data = 0;
video   = 0;
cmin    = [238/255 130/255 238/255];  % magenta/purple: minus end
cplus   = [21/255 244/255 238/255];   % light blue: plus end

%% parameter initialization
trials = size(xmin_postax, 3);

num_mt = size(xmin_postax, 1);
num_particles = 200;
duration = 10; %minutes
dt = .01; % time step, seconds
time_vec = 0:1:duration*60;
time_steps = 1+duration*60/dt;

domain_width = 250; %microns; matches MT_axon_exec injury scenarios
loc_right_boundary = domain_width;
domain_height = 10; %microns; matches MT_axon_exec
end_delta = 20; %distance from end to consider localization

Rm = 12.5; %MT radius (nm)
d0 = 0.8; % particle radius (nm)
r = 5; % critical distance for binding (nm)
critical_distance = (Rm+d0+r)/1000; %microns

K = 1;  %threshold for moving from transport to diffusion

Dc = 1; % 0.8375 micron^2/s from cargo transport code
V = 0.5; % 0.0491 microns/s from cargo transport code
results = struct;

alpha_diff = 0.3;
alpha_trans = 0.8;

for k = 1:trials
    k
    xmin = xmin_postax(:,:,k);
    xplus = xplus_postax(:,:,k);
    ymin = ymin_postax(:,:,k);
    yplus = yplus_postax(:,:,k);
    %% initialize MT
    minus_end = [xmin(:,1)';ymin(:,1)'];
    plus_end = [xplus(:,1)';yplus(:,1)'];
    y_pos = [minus_end;plus_end];
    
    right_side = min(xplus(:,1),100);
    left_side = max(xmin(:,1),0);
    mt_length = right_side-left_side;
    mt_length = mt_length(mt_length>=0);
    results.tot_mt_length(k,1) = sum(mt_length);
    results.num_mt_in_domain(k,1) = length(mt_length);
    
    
    %% initialize particle locations and matrices to store location and state over time
    x_loc = zeros(num_particles,2,length(time_vec));
    plus_cargo = [ones(floor(num_particles/2),1);zeros(ceil(num_particles/2),1)];
    x_loc(:,:,1) = [domain_width*rand(num_particles,1),domain_height*rand(num_particles,1)];
    state = zeros(num_particles, length(time_vec));
    s_new = state(:,1);
    x_new = x_loc(:,:,1);
    
    %% start video writer
    if video ==1
        writerObj = VideoWriter(['Agent_Based_1dt_vid',date,'.mp4'],'MPEG-4');
        writerObj.FrameRate = 15;
        ntimes = 1;
        open(writerObj);
        F(ntimes) = struct('cdata',[],'colormap',[]);
        hFig = figure('Renderer', 'zbuffer');
        clf;
        
        f=figure(1);hold off
        f.Position = [100 100 800 200];
        plot([loc_right_boundary-domain_width,loc_right_boundary], [domain_height,domain_height],'k')
        hold on
        plot([loc_right_boundary-domain_width,loc_right_boundary], [0,0],'k')
        if proximal ==1
            plot([loc_right_boundary,loc_right_boundary],[0,domain_height],'k')
            
        else
            plot([0,0],[0,domain_height],'k')
            
        end
        scatter(y_pos(1,:),y_pos(2,:),10,'MarkerEdgeColor',cmin,'MarkerFaceColor',cmin,'Marker','<');
        scatter(y_pos(3,:),y_pos(4,:),10,'MarkerEdgeColor',cplus,'MarkerFaceColor',cplus,'Marker','>');
        plot([y_pos(1,:);y_pos(3,:)],[y_pos(2,:);y_pos(4,:)],'k')
        axis([-5,loc_right_boundary+5, -5, 15])
        diff_x_plus = find(~state(:,1)& plus_cargo);
        trans_x_plus = find(state(:,1)&plus_cargo);
        diff_x_minus = find(~state(:,1)& ~plus_cargo);
        trans_x_minus = find(state(:,1)& ~plus_cargo);
        diffp = scatter(x_loc(diff_x_plus,1,1),x_loc(diff_x_plus,2,1),[],'MarkerFaceColor','b','MarkerEdgeColor','b',...
            'MarkerFaceAlpha',alpha_diff,'MarkerEdgeAlpha',alpha_diff, 'DisplayName','Plus Cargo, Diffusion');
        transp = scatter(x_loc(trans_x_plus,1,1),x_loc(trans_x_plus,2,1),[],'MarkerFaceColor','b','MarkerEdgeColor','b',...
            'MarkerFaceAlpha',alpha_trans,'MarkerEdgeAlpha',alpha_trans, 'DisplayName','Plus Cargo, Transport');
        diffm = scatter(x_loc(diff_x_minus,1,1),x_loc(diff_x_minus,2,1),[],'MarkerFaceColor','r','MarkerEdgeColor','r',...
            'MarkerFaceAlpha',alpha_diff,'MarkerEdgeAlpha',alpha_diff,'DisplayName','Minus Cargo, Diffusion');
        transm = scatter(x_loc(trans_x_minus,1,1),x_loc(trans_x_minus,2,1),[],'MarkerFaceColor','r','MarkerEdgeColor','r',...
            'MarkerFaceAlpha',alpha_trans,'MarkerEdgeAlpha',alpha_trans,'DisplayName','Minus Cargo, Transport');
                title(['t = ', num2str(floor((0)/60)),' min ', num2str(mod(0,60)),' sec'])
        %legend([diffp,transp,diffm,transm])
        F(1) = getframe(gcf);
        writeVideo(writerObj,F(1));
        
        writerObj2 = VideoWriter(['Agent_Based_mts',date,'.mp4'],'MPEG-4');
        writerObj2.FrameRate = 5;
        ntimes = 1;
        open(writerObj2);
        F(ntimes) = struct('cdata',[],'colormap',[]);
        hFig = figure('Renderer', 'zbuffer');
        clf;
        

    end
    %% loop through particles for each time step
    for t = 2:time_steps
        %% update MT end locations with dynamic
        if  mod(t,1/dt)==1
            second = floor(t*dt);
            minus_end = [xmin(:,second)';ymin(:,second)'];
            plus_end = [xplus(:,second)';yplus(:,second)'];
            y_pos = [minus_end;plus_end];
            
            right_side = min(xplus(:,second),100);
            left_side = max(xmin(:,second),0);
            mt_length = right_side-left_side;
            mt_length = mt_length(mt_length~=0);
            results.tot_mt_length(k,second+1) = sum(abs(mt_length));
            results.num_mt_in_domain(k,second+1) = length(mt_length);
        end
        
        [x_new,s_new] = cargo_movement(cargo_mode,x_new,s_new,y_pos,plus_cargo, ...
            num_mt,critical_distance,K,dt,Dc,V,domain_width,domain_height, ...
            loc_right_boundary);
        
        %% store state/location and plot figure at 1 second intervals
        if  mod(t,1/dt)==1
            second_index = floor(t*dt)+1;
            x_loc(:,:,second_index) = x_new;
            state(:,second_index) = s_new;
            
            if video ==1
                f= figure(1);hold off
                f.Position = [100 100 800 200];
                plot([loc_right_boundary-domain_width,loc_right_boundary], [domain_height,domain_height],'k')
                hold on
                plot([loc_right_boundary-domain_width,loc_right_boundary], [0,0],'k')
                if proximal == 1
                    plot([loc_right_boundary,loc_right_boundary],[0,domain_height],'k')
                    
                else
                    plot([0,0],[0,domain_height],'k')
                    
                end
                scatter(y_pos(1,:),y_pos(2,:),10,'MarkerEdgeColor',cmin,'MarkerFaceColor',cmin,'Marker','<');
                scatter(y_pos(3,:),y_pos(4,:),10,'MarkerEdgeColor',cplus,'MarkerFaceColor',cplus,'Marker','>');
                plot([y_pos(1,:);y_pos(3,:)],[y_pos(2,:);y_pos(4,:)],'k')
                axis([-5,loc_right_boundary+5, -5, 15])
                diff_x_plus = find(~state(:,second_index)& plus_cargo);
                trans_x_plus = find(state(:,second_index)&plus_cargo);
                diff_x_minus = find(~state(:,second_index)& ~plus_cargo);
                trans_x_minus = find(state(:,second_index)& ~plus_cargo);
                diffp = scatter(x_loc(diff_x_plus,1,second_index),x_loc(diff_x_plus,2,second_index),[],'MarkerFaceColor','b','MarkerEdgeColor','b',...
                    'MarkerFaceAlpha',alpha_diff,'MarkerEdgeAlpha',alpha_diff, 'DisplayName','Plus Cargo, Diffusion');
                transp = scatter(x_loc(trans_x_plus,1,second_index),x_loc(trans_x_plus,2,second_index),[],'MarkerFaceColor','b','MarkerEdgeColor','b',...
                    'MarkerFaceAlpha',alpha_trans,'MarkerEdgeAlpha',alpha_trans, 'DisplayName','Plus Cargo, Transport');
                diffm = scatter(x_loc(diff_x_minus,1,second_index),x_loc(diff_x_minus,2,second_index),[],'MarkerFaceColor','r','MarkerEdgeColor','r',...
                    'MarkerFaceAlpha',alpha_diff,'MarkerEdgeAlpha',alpha_diff,'DisplayName','Minus Cargo, Diffusion');
                transm = scatter(x_loc(trans_x_minus,1,second_index),x_loc(trans_x_minus,2,second_index),[],'MarkerFaceColor','r','MarkerEdgeColor','r',...
                    'MarkerFaceAlpha',alpha_trans,'MarkerEdgeAlpha',alpha_trans,'DisplayName','Minus Cargo, Transport');
                
                title(['t = ', num2str(floor((second_index-1)/60)),' min ', num2str(mod(second_index-1,60)),' sec'])
                %legend([diffp,transp,diffm,transm])
                
                F(second_index) = getframe(gcf);
                writeVideo(writerObj,F(second_index));
                
            end
        end
    end
    %% cargo location data processing
    results.x_loc{k} = x_loc;
    results.mean_x(k,:) = mean(x_loc(:,1,:),1);
    
    cargo_spots = zeros(num_particles,length(time_vec));
    cargo_index = find(abs(domain_width-x_loc(:,1,:))<end_delta);
    cargo_spots([cargo_index]) = 1;
    results.cargo_fraction(k,:) = sum(cargo_spots,1)./num_particles;
    
    %results.eff_vel = {};
    [~,time_first] = max(cargo_spots~=0,[],2);
    linearInd = sub2ind(size(x_loc),(1:num_particles)',ones(num_particles,1),time_first);
    results.eff_vel{k} = (x_loc(linearInd)-x_loc(1:end,1,1))./time_vec(time_first(1:end))';
    
    state_01 = zeros(num_particles, length(time_vec));
    state_01(state~=0) = 1;
    results.transport_prop(k,:) = sum(state_01)/num_particles;
    
    if video ==1
        close(writerObj);
        %close(writerObj2);
    end
            
end

results.mean_cargo_loc = mean(results.mean_x,1);
results.mean_cargo_frac = mean(results.cargo_fraction,1);
results.mean_trans_prop = mean(results.transport_prop,1);
results.mean_mt_length = mean(results.tot_mt_length(:,1));
results.mean_num_mt = mean(results.num_mt_in_domain(:,1));
results.all_eff_vel = horzcat(results.eff_vel{:});
results.average_eff_vel = mean(results.all_eff_vel,'all',"omitnan");

results.average_num_mt_per_trial = mean(results.num_mt_in_domain,2);
results.average_tot_mt_length_per_trial = mean(results.tot_mt_length,2);
results.average_num_mt_overall = mean(results.average_num_mt_per_trial);
results.average_tot_mt_overall = mean(results.average_tot_mt_length_per_trial);

if post_proc ==1
    plotresults_cargo_trap_dynamics
end

if save_data == 1
    fileName = ['Agent_model_',num2str(num_particles),'particles_',num2str(num_mt),'MTs_',...
        num2str(duration),'mins_',num2str(V),'velocity_',num2str(Dc),'diffusion_',...
        date,'.mat'];
    close all;
    save(fileName,'results')
    close all;
end
