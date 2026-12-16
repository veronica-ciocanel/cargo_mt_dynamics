close all; clear
addpath(fullfile(fileparts(mfilename('fullpath')),'functions'));

% USER INPUT REQUIRED:
% Generate healthy-MT trajectories with MT_axon_exec.m, then prepare these
% arrays from a 2-minute segment (one sample per second, including both ends):
%   xmin_hr6, ymin_hr6, xplus_hr6, yplus_hr6, mtangle_hr6
% Each array must be numMT-by-121-by-numTrials. Derive mtangle_hr6 in degrees
% from the endpoints at each time point (atan2d(yplus_hr6-ymin_hr6,
% xplus_hr6-xmin_hr6)).
% Replace the empty placeholders with your generated data.
xmin_hr6 = [];
ymin_hr6 = [];
xplus_hr6 = [];
yplus_hr6 = [];
mtangle_hr6 = [];

if isempty(xmin_hr6) || isempty(ymin_hr6) || isempty(xplus_hr6) || ...
        isempty(yplus_hr6) || isempty(mtangle_hr6) || ...
        ~isequal(size(xmin_hr6), size(ymin_hr6), size(xplus_hr6), ...
        size(yplus_hr6), size(mtangle_hr6)) || size(xmin_hr6, 2) ~= 121
    error('cargo_ABM_dynamic_periodic:MissingMTData', ...
        ['Provide matching MT endpoint and angle arrays with 121 samples ' ...
        'per trial (0-120 seconds) in the USER INPUT block.']);
end

%% code options
%rng(1)
tic
post_proc = 1;
save_data = 0;
video = 1;

cmin    = [238/255 130/255 238/255];  % magenta/purple: minus end
cplus   = [21/255 244/255 238/255];   % light blue: plus end


%% parameter initialization
trials = size(xmin_hr6, 3);
num_mt = size(xmin_hr6, 1);
num_particles = 100;
duration = 2; %minutes
dt = .01; % time step, seconds
time_vec = 0:1:duration*60;
time_steps = 1+duration*60/dt;

domain_width = 100; %microns
domain_height = 10;
end_delta = 20; %distance from end to consider localization

Rm = 12.5; %MT radius (nm)
d0 = 0.8; % particle radius (nm)
r = 5; % critical distance for binding (nm)
critical_distance = (Rm+d0+r)/1000; %microns

K = 1;  %threshold for moving from transport to diffusion

Dc = 1; % 0.8375 micron^2/s from cargo transport code
V = 0.5; % 0.0491 microns/s from cargo transport code

results = struct;
for k = 1:trials
    k
    %% set up MTs
    MT_curr = [xmin_hr6(:,1,k),ymin_hr6(:,1,k),xplus_hr6(:,1,k),yplus_hr6(:,1,k)];
    MTangle_curr = mtangle_hr6(:,1,k);
    [MTs_new,angles_new,mt_connection,true_ends,mt_parent] = ...
        adjust_MTs_period(MT_curr,MTangle_curr,domain_width);
    
    y_pos = MTs_new';
    minus_end = y_pos(1:2,:);
    plus_end = y_pos(3:4,:);
    eff_num_mt = size(MTs_new, 1);
    plot_plusends = find(true_ends.plusEnd);
    plot_minusends = find(true_ends.minusEnd);
    
    mt_length = hypot(plus_end(1,:) - minus_end(1,:), ...
        plus_end(2,:) - minus_end(2,:));
    
    results.tot_mt_length(k,1) = sum(mt_length);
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
        writerObj.FrameRate = 5;
        ntimes = 1;
        open(writerObj);
        F(ntimes) = struct('cdata',[],'colormap',[]);
        hFig = figure('Renderer', 'zbuffer');
        clf;     
        
        f = figure(1);hold off
        f.Position = [100 100 800 200];
        plot([0,domain_width], [domain_height,domain_height],'k')
        hold on
        plot([0,domain_width], [0,0],'k')
        m1 = scatter(y_pos(1,plot_minusends),y_pos(2,plot_minusends),10,'MarkerEdgeColor',cmin,'MarkerFaceColor',cmin,'Marker','<','DisplayName','MT minus ends');
        m2 = scatter(y_pos(3,plot_plusends),y_pos(4,plot_plusends),10,'MarkerEdgeColor',cplus,'MarkerFaceColor',cplus,'Marker','>','DisplayNam','MT plus ends');
        plot([y_pos(1,:);y_pos(3,:)],[y_pos(2,:);y_pos(4,:)],'k')
        axis([0, domain_width, -5, 18])
        diff_x_plus = find(~state(:,1)& plus_cargo);
        trans_x_plus = find(state(:,1)&plus_cargo);
        diff_x_minus = find(~state(:,1)& ~plus_cargo);
        trans_x_minus = find(state(:,1)& ~plus_cargo);
        c1 = scatter(x_loc(diff_x_plus,1,1),x_loc(diff_x_plus,2,1),[],'MarkerFaceColor','b','MarkerEdgeColor','b',...
           'MarkerFaceAlpha',.2,'MarkerEdgeAlpha',.2, 'DisplayName','Plus Cargo, Diffusion');
        c2 = scatter(x_loc(trans_x_plus,1,1),x_loc(trans_x_plus,2,1),[],'MarkerFaceColor','b','MarkerEdgeColor','b',...
           'MarkerFaceAlpha',1,'MarkerEdgeAlpha',1, 'DisplayName','Plus Cargo, Transport');
        c3 = scatter(x_loc(diff_x_minus,1,1),x_loc(diff_x_minus,2,1),[],'MarkerFaceColor','r','MarkerEdgeColor','r',...
           'MarkerFaceAlpha',.2,'MarkerEdgeAlpha',.2,'DisplayName','Minus Cargo, Diffusion');
        c4 = scatter(x_loc(trans_x_minus,1,1),x_loc(trans_x_minus,2,1),[],'MarkerFaceColor','r','MarkerEdgeColor','r',...
           'MarkerFaceAlpha',1,'MarkerEdgeAlpha',1,'DisplayName','Minus Cargo, Transport');
        title(['t = ', num2str(0),' sec'])
        %legend([c1 c2 c3 c4])
        %set(gca,'Visible','off')
        F(1) = getframe(gcf);
        writeVideo(writerObj,F(1));
    end
    %% loop through particles for each time step
    for t = 2:time_steps
        %% set up MTs
        if  mod(t,1/dt)==1
            second = floor(t*dt);
            
            MT_curr = [xmin_hr6(:,1+second,k),ymin_hr6(:,1+second,k),xplus_hr6(:,1+second,k),yplus_hr6(:,1+second,k)];
            MTangle_curr = mtangle_hr6(:,1+second,k);
            [MTs_new,angles_new,mt_connection,true_ends,mt_parent,s_new] = ...
                update_periodic_MTs(MT_curr,MTangle_curr,domain_width, ...
                x_new,s_new,mt_parent);
            y_pos = MTs_new';
            eff_num_mt = size(MTs_new, 1);

            minus_end = y_pos(1:2,:);
            plus_end = y_pos(3:4,:);
            plot_plusends = find(true_ends.plusEnd);
            plot_minusends = find(true_ends.minusEnd);
            
            mt_length = hypot(plus_end(1,:) - minus_end(1,:), ...
                plus_end(2,:) - minus_end(2,:));
            results.tot_mt_length(k,second+1) = sum(mt_length);           
            
        end
        %% cargo movement
        [x_new,s_new] = cargo_movement('healthy',x_new,s_new,y_pos,plus_cargo, ...
            num_mt,critical_distance,K,dt,Dc,V,domain_width,domain_height, ...
            mt_connection,true_ends);
        
        %% store state/location and plot figure at 1 second intervals
        if  mod(t,1/dt)==1
            second_index = floor(t*dt)+1;
            x_loc(:,:,second_index) = x_new;
            state(:,second_index) = s_new;
            
            if video ==1
                f = figure(1);hold off
                f.Position = [100 100 800 200];
                plot([0,domain_width], [domain_height,domain_height],'k')
                hold on
                plot([0,domain_width], [0,0],'k')
                axis([0, domain_width, -5, 18])
                m1 = scatter(y_pos(1,plot_minusends),y_pos(2,plot_minusends),10,'MarkerEdgeColor',cmin,'MarkerFaceColor',cmin,'Marker','<','DisplayName','MT minus ends');
                m2 = scatter(y_pos(3,plot_plusends),y_pos(4,plot_plusends),10,'MarkerEdgeColor',cplus,'MarkerFaceColor',cplus,'Marker','>','DisplayNam','MT plus ends');
                plot([y_pos(1,:);y_pos(3,:)],[y_pos(2,:);y_pos(4,:)],'k')
                diff_x_plus = find(~state(:,second_index)& plus_cargo);
                trans_x_plus = find(state(:,second_index)&plus_cargo);
                diff_x_minus = find(~state(:,second_index)& ~plus_cargo);
                trans_x_minus = find(state(:,second_index)& ~plus_cargo);
                c1 = scatter(x_loc(diff_x_plus,1,second_index),x_loc(diff_x_plus,2,second_index),[],'MarkerFaceColor','b','MarkerEdgeColor','b',...
                    'MarkerFaceAlpha',.2,'MarkerEdgeAlpha',.2, 'DisplayName','Plus Cargo, Diffusion');
                c2 = scatter(x_loc(trans_x_plus,1,second_index),x_loc(trans_x_plus,2,second_index),[],'MarkerFaceColor','b','MarkerEdgeColor','b',...
                    'MarkerFaceAlpha',1,'MarkerEdgeAlpha',1,'DisplayName','Plus Cargo, Transport');
                c3 = scatter(x_loc(diff_x_minus,1,second_index),x_loc(diff_x_minus,2,second_index),[],'MarkerFaceColor','r','MarkerEdgeColor','r',...
                    'MarkerFaceAlpha',.2,'MarkerEdgeAlpha',.2,'DisplayName','Minus Cargo, Diffusion');
                c4 = scatter(x_loc(trans_x_minus,1,second_index),x_loc(trans_x_minus,2,second_index),[],'MarkerFaceColor','r','MarkerEdgeColor','r',...
                    'MarkerFaceAlpha',1,'MarkerEdgeAlpha',1,'DisplayName','Minus Cargo, Transport');
                title(['t = ', num2str(second_index-1),' sec'])
                %legend([c1 c2 c3 c4])
                %set(gca,'Visible','off')
                F(second_index) = getframe(gcf);
                writeVideo(writerObj,F(second_index));
            end
        end
    end
    toc
    %% cargo location data processing
    panels = 2*floor(duration)+1;
    results.mean_x(k,:) = mean(x_loc(:,1,:),1);
    sections = 10;
    results.sect_vec = (0+domain_width/sections):sections:domain_width;
    results.cargo_plus_density(k,:) = zeros(1,sections);
    results.cargo_minus_density(k,:) = zeros(1,sections);
    
    for j = 1:sections
        results.cargo_plus_density(k,j) = length(find(plus_cargo&x_loc(:,1,end)<j*(domain_width/sections)));
        results.cargo_plus_density(k,j) = results.cargo_plus_density(k,j)-sum(results.cargo_plus_density(k,1:j-1));
        results.cargo_minus_density(k,j) = length(find(~plus_cargo&x_loc(:,1,end)<j*(domain_width/sections)));
        results.cargo_minus_density(k,j) = results.cargo_minus_density(k,j)-sum(results.cargo_minus_density(k,1:j-1));
        
    end
    results.cargo_plus_density(k,:) = results.cargo_plus_density(k,:)/(num_particles/2);
    results.cargo_minus_density(k,:) = results.cargo_minus_density(k,:)/(num_particles/2);
    
    cargo_spots = zeros(num_particles,length(time_vec));
    cargo_index = find(abs(domain_width-x_loc(:,1,:))<end_delta);
    cargo_spots([cargo_index]) = 1;
    results.cargo_fraction(k,:) = sum(cargo_spots,1)./num_particles;
    
    %eff velocity once within end delta
    [~,time_first] = max(cargo_spots~=0,[],2);
    linearInd = sub2ind(size(x_loc),(1:num_particles)',ones(num_particles,1),time_first);
    [dim1,dim2,dim3] = ind2sub(size(x_loc),linearInd);
    results.eff_vel{k} = (x_loc(linearInd)-x_loc(1:end,1,1))./time_vec(time_first(1:end))';
    
    results.cargo_10sectoend_loc(:,:,k) = x_loc(:,:,end-10);
    results.cargo_end_loc(:,:,k) = x_loc(:,:,end);
    
    %eff velocity every 30 seconds
    eff_vel_30_plus = zeros(panels-1,num_particles/2);
    eff_vel_30_min = zeros(panels-1,num_particles/2);
    for j = 1:panels-1
        new_loc_plus = x_loc(1:floor(num_particles/2),:,1+30*j);
        old_loc_plus = x_loc(1:floor(num_particles/2),:,1+30*(j-1));
        new_loc_min = x_loc(1+floor(num_particles/2):end,:,1+30*j);
        old_loc_min = x_loc(1+floor(num_particles/2):end,:,1+30*(j-1));
%         for h = 1:length(new_loc_plus)
%             if new_loc_plus(h,1)<old_loc_plus(h,1)-50
%                 new_loc_plus(h,1) = new_loc_plus(h,1)+domain_width;
%             end
%         end
%         for h = 1:length(new_loc_min)
%             if new_loc_min(h,1)>old_loc_min(h,1)+50
%                 new_loc_min(h,1) = new_loc_min(h,1)-domain_width;
%             end
%         end
        eff_vel_30_plus(j,:) = sign(new_loc_plus(:,1)-old_loc_plus(:,1)).*vecnorm(new_loc_plus-old_loc_plus,2,2)./30;
        eff_vel_30_min(j,:) = sign(new_loc_min(:,1)-old_loc_min(:,1)).*vecnorm(new_loc_min-old_loc_min,2,2)./30;
        
        %adjust for periodic conditions
        adjust_plus_negative = find(eff_vel_30_plus(j,:)<-Dc);
        eff_vel_30_plus(j,adjust_plus_negative) = eff_vel_30_plus(j,adjust_plus_negative)+domain_width/30;
        adjust_plus_positive = find(eff_vel_30_plus(j,:)>Dc);
        eff_vel_30_plus(j,adjust_plus_positive) = eff_vel_30_plus(j,adjust_plus_positive)-domain_width/30;
        adjust_minus_negative = find(eff_vel_30_min(j,:)<-Dc);
        eff_vel_30_min(j,adjust_minus_negative) = eff_vel_30_min(j,adjust_minus_negative)+domain_width/30;
        adjust_minus_positive = find(eff_vel_30_min(j,:)>Dc);
        eff_vel_30_min(j,adjust_minus_positive) = eff_vel_30_min(j,adjust_minus_positive)-domain_width/30;
        
    end
    results.eff_vel_30{k} = [reshape(eff_vel_30_plus,1,[]);reshape(eff_vel_30_min,1,[])];
    
    %transport vs diffusion
    state_01 = zeros(num_particles, length(time_vec));
    state_01(state~=0) = 1;
    
    transport_prop = sum(state_01)/num_particles;
    transport_prop_plus = sum(state_01(find(plus_cargo==1),:))/(sum(plus_cargo));
    transport_prop_minus = sum(state_01(find(plus_cargo==0),:))/(num_particles-sum(plus_cargo));
    
    results.transport_prop(k,:) = transport_prop;
    results.transport_prop_plus(k,:) = transport_prop_plus;
    results.transport_prop_minus(k,:) = transport_prop_minus;
    
    if video ==1
        close(writerObj);
    end
end

results.mean_cargo_loc = mean(results.mean_x,1);
results.mean_cargo_plus_density = mean(results.cargo_plus_density,1);
results.mean_cargo_minus_density = mean(results.cargo_minus_density,1);
results.mean_trans_prop = mean(results.transport_prop,1);
results.all_eff_vel = horzcat(results.eff_vel{:});
results.average_eff_vel = mean(results.all_eff_vel,'all',"omitnan");

%% Kernel density with periodic boundaries
% Cargo Kernel Density
n_steps = 200;
bandwidth = 5;
x_kden = linspace(0,100,n_steps);
plus_cargo_end_x = squeeze(results.cargo_end_loc(find(plus_cargo==1),1,:));
minus_cargo_end_x = squeeze(results.cargo_end_loc(find(plus_cargo==0),1,:));
fm = zeros(trials,n_steps);
fp = zeros(trials,n_steps);

L = 100;  % Periodic domain length

for i = 1:trials
    % Wrap positions into [0,L)
    xm = mod(minus_cargo_end_x(:,i), L);
    xp = mod(plus_cargo_end_x(:,i), L);

    % Add periodic copies on either side of the domain
    xm_periodic = [xm-L; xm; xm+L];
    xp_periodic = [xp-L; xp; xp+L];

    % Multiply by 3 to compensate for tripling the sample count
    fm(i,:) = 3 * ksdensity(xm_periodic, x_kden, ...
                            'Bandwidth', bandwidth);
    fp(i,:) = 3 * ksdensity(xp_periodic, x_kden, ...
                            'Bandwidth', bandwidth);
end

y_plus  = mean(fp)';
dy_plus = std(fp)';
y_minus  = mean(fm)';
dy_minus = std(fm)';
alpha = 0.2;         % transparency of standard deviation cloud

figure
hold on
%plot(x_kden,fp,'b')
plot(x_kden,mean(fp),'b','LineWidth',2);
p(2) = fill([x_kden';flipud(x_kden')],[y_plus-dy_plus;flipud(y_plus+dy_plus)],'b','HandleVisibility','off');
set(p(2),'FaceColor','b','EdgeColor','b',...
    'FaceAlpha',alpha,'EdgeAlpha',alpha,'HandleVisibility','off');
%plot(x_kden,fm,'r')
plot(x_kden,mean(fm),'r','LineWidth',2);
m(2) = fill([x_kden';flipud(x_kden')],[y_minus-dy_minus;flipud(y_minus+dy_minus)],'b','HandleVisibility','off');
set(m(2),'FaceColor','r','EdgeColor','r',...
    'FaceAlpha',alpha,'EdgeAlpha',alpha,'HandleVisibility','off');

xlabel('Domain ($\mu$m)','Interpreter','Latex')
ylabel('Cargo Density')
%title('Average Cargo Density')
legend('Plus Cargo','Minus Cargo')
set(gca,'FontSize',14)

%% Effective Velocity
eff_velocity = cell2mat(results.eff_vel_30);

figure
hold on
histogram(eff_velocity(1,:),'FaceColor','b','FaceAlpha',0.65,'BinWidth',0.025)
histogram(eff_velocity(2,:),'FaceColor','r','FaceAlpha',0.65,'BinWidth',0.025)
%title('Effective Velocity')
legend('Plus Cargo','Minus Cargo')
xlabel('Effective Velocity ($\mu$m/s)','Interpreter','Latex')
set(gca,'FontSize',14)
%% proportion in transport
RGB = get(groot,"FactoryAxesColorOrder");
figure(6)
hold on
% plot(time_vec,100*mean(results.transport_prop),'Color',RGB(3,:),'LineWidth',2)
% plot(time_vec,100-100*mean(results.transport_prop),'Color',RGB(4,:),'LineWidth',2)
% %plot(time_vec,mean(results.transport_prop_plus),'LineWidth',2)
% %plot(time_vec,mean(results.transport_prop_minus),'LineWidth',2)

y_transport  = mean(100*results.transport_prop);
dy_transport = std(100*results.transport_prop);
diff_prop = 1-results.transport_prop;
y_diffusion = mean(100*diff_prop);
dy_diffusion = std(100*diff_prop);

alpha = 0.2;         % transparency of standard deviation cloud
%plot(x_kden,fp,'b')
plot(time_vec,y_transport,'Color',RGB(3,:),'LineWidth',2);
p(2) = fill([time_vec,fliplr(time_vec)],[y_transport-dy_transport,fliplr(y_transport+dy_transport)],'b','HandleVisibility','off');
set(p(2),'FaceColor',RGB(3,:),'EdgeColor',RGB(3,:),...
    'FaceAlpha',alpha,'EdgeAlpha',alpha,'HandleVisibility','off');
%plot(x_kden,fm,'r')
plot(time_vec,y_diffusion,'Color',RGB(4,:),'LineWidth',2);
p(2) = fill([time_vec,fliplr(time_vec)],[y_diffusion-dy_diffusion,fliplr(y_diffusion+dy_diffusion)],'r','HandleVisibility','off');
set(p(2),'FaceColor',RGB(4,:),'EdgeColor',RGB(4,:),...
    'FaceAlpha',alpha,'EdgeAlpha',alpha,'HandleVisibility','off');


%legend('transport','diffusion')
xlabel('Time (sec)')
ylabel('% of cargo')
%title('Proportion of Particles in Transport')
set(gca,'FontSize',14)
ylim([0,100])
xlim([0,120])
yticks([0:25:100])
xticks([0:60:120])

%% save data
if save_data == 1
    fileName = ['Agent_model_',num2str(num_particles),'particles_',num2str(num_mt),'MTs_',...
        num2str(duration),'mins_',num2str(V),'velocity_',num2str(Dc),'diffusion_',...
        date,'.mat'];
    close all;
    save(fileName)
    close all;
end
