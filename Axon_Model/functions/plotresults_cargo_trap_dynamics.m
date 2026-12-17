lowerbound = 1;
mt_domain = [lowerbound:1:domain_width];
alpha = 0.2;
alpha_trans = 0.8;
%% MTS
timesteps = 600; %seconds
trials = size(xmin_postax, 3);
pm_mts = zeros(2,domain_width,timesteps+1,trials);
end_lengths_mts = [];
for k = 1:trials
    xmin = xmin_postax(:,:,k) ;
    ymin = ymin_postax(:,:,k) ;
    xplus = xplus_postax(:,:,k) ;
    yplus = yplus_postax(:,:,k) ;
    for j = 1:timesteps+1
        minus_end = [xmin(:,j)';ymin(:,j)'];
        plus_end = [xplus(:,j)';yplus(:,j)'];
        polarity_indicator = sign(plus_end(1,:)-minus_end(1,:));
        for i = 1:num_mt
            curr_plus = ceil(plus_end(1,i));
            curr_minus = ceil(minus_end(1,i));
            curr_pol = polarity_indicator(i);
            if curr_pol ==1
                index = 1;
                curr_plus = min(domain_width,curr_plus);
                curr_minus = max(1,curr_minus);
            elseif curr_pol ==-1
                index = 2;
                curr_plus = max(1,curr_plus);
                curr_minus = min(domain_width,curr_minus);
            end
            pm_mts(index,curr_minus:curr_pol:curr_plus,j,k) = pm_mts(index,curr_minus:curr_pol:curr_plus,j,k)+1;
        end
    end
    end_lengths_mts = [end_lengths_mts;vecnorm(plus_end-minus_end)];
end

figure()
histogram(end_lengths_mts,'Normalization','Probability')
title('MT Ending Lengths - all trials')
ylabel('Probability')
xlabel('Length (microns)')
mean_pm_mts = mean(pm_mts,4);
std_pm_mts = std(pm_mts,[],4);

%% Cargo
spatial_steps = domain_width;
time_steps = 601;
bandwidth = 5;
x_kden = [lowerbound:1:domain_width];
plus_cargo = [ones(floor(num_particles/2),1);zeros(ceil(num_particles/2),1)];

pm_cargo = zeros(2,spatial_steps,time_steps,trials);

for k = 1:trials
    x_loc = results.x_loc{k} ;
    for j = 1:time_steps
        plus_cargo_end_x = squeeze(x_loc(plus_cargo==1,1,j));
        minus_cargo_end_x = squeeze(x_loc(plus_cargo~=1,1,j));
        
        [pm_cargo(2,:,j,k),~] = ksdensity(minus_cargo_end_x(:,1),x_kden,'Bandwidth',bandwidth);
        [pm_cargo(1,:,j,k),~] = ksdensity(plus_cargo_end_x(:,1),x_kden,'Bandwidth',bandwidth);
    end
end

mean_pm_cargo = mean(pm_cargo,4);
std_pm_cargo = std(pm_cargo,[],4);

%% Heat Maps
time_vec = 0:1/60:10;

% Desired maximum colors
colors = [
    0,       0,       1;       % Blue
    1,       0,       0;       % Red
    21/255,  244/255, 238/255  % Turquoise
    238/255, 130/255, 238/255; % Violet
];

% Generate monochromatic colormaps
n = 256;
cmap = cell(4,1);

for i = 1:4
    cmap{i} = [
        linspace(1, colors(i,1), n)', ...
        linspace(1, colors(i,2), n)', ...
        linspace(1, colors(i,3), n)'
    ];
end

time_heat_map = time_vec'*ones(1,length(x_kden));
domain_heat_map = ones(length(time_vec),1)*x_kden;
mean_plus_cargo = squeeze(mean_pm_cargo(1,:,:))';
fig = figure(2);
tiledlayout(2, 2, 'TileSpacing', 'compact');
nexttile
pcolor(domain_heat_map,time_heat_map,mean_plus_cargo);
%yline(60,'w--')
%text(-174,70,'Axotomy','Color','white','FontSize',10)
xlabel('Domain (\mum)','Interpreter','tex')
ylabel('min post-injury')
%title('Plus Cargo Density ')
shading interp;
colormap(gca, cmap{1})
colorbar;
set(gca,'FontSize',12)
%caxis([0,0.027])

mean_minus_cargo = squeeze(mean_pm_cargo(2,:,:))';
nexttile
pcolor(domain_heat_map,time_heat_map,mean_minus_cargo);
%yline(60,'w--')
%text(-174,70,'Axotomy','Color','white','FontSize',10)
xlabel('Domain (\mum)','Interpreter','tex')
ylabel('min post-injury')
%title('Minus Cargo Density ')
shading interp;
colormap(gca, cmap{2})
colorbar;
set(gca,'FontSize',12)

mean_plus_mts = squeeze(mean_pm_mts(1,:,:))';
nexttile
pcolor(domain_heat_map,time_heat_map,mean_plus_mts);
%yline(60,'w--')
%text(-174,70,'Axotomy','Color','white','FontSize',10)
xlabel('Domain (\mum)','Interpreter','tex')
ylabel('min post-injury')

%title('Plus MTs')
shading interp;
colormap(gca, cmap{3})
colorbar;
set(gca,'FontSize',12)

mean_minus_mts = squeeze(mean_pm_mts(2,:,:))';
nexttile
pcolor(domain_heat_map,time_heat_map,mean_minus_mts);
%yline(60,'w--')
%text(-174,70,'Axotomy','Color','white','FontSize',10)
xlabel('Domain (\mum)','Interpreter','tex')
ylabel('min post-injury')
%title('Minus MTs')
shading interp;
colormap(gca, cmap{4})
colorbar;
set(gca,'FontSize',12)




%%
% Define grid dimensions
numRows = 5;
numCols = 2;
rowTitles = {'1 sec pre injury','injury', '3 min post injury', '6 min post injury','10 min post injury'};
time_points = [1,2,181, 361, 601];

figure();
% 1. Create the main layout container (numRows x 1)
mainLayout = tiledlayout(numRows, 1, 'TileSpacing', 'compact');

% 2. Loop through each row
for r = 1:numRows
    % Create a sub-layout inside the main layout for the current row
    rowLayout = tiledlayout(mainLayout, 1, numCols,'TileSpacing','tight');
    rowLayout.Layout.Tile = r; % Assign it to the current row slot
    
    % Populate the columns in this specific row
        ax = nexttile(rowLayout);
        curr_time = time_points(r);
        mean_curr_mts = mean_pm_mts(:,:,curr_time);
        std_curr_mts = std_pm_mts(:,:,curr_time);
        
        plot(mt_domain,mean_curr_mts(1,:),'Color',cplus,'LineWidth',2);
        hold on
        p(1) = fill([mt_domain,fliplr(mt_domain)]',[mean_curr_mts(1,:)-std_curr_mts(1,:),fliplr(mean_curr_mts(1,:)+std_curr_mts(1,:))]',cplus,'HandleVisibility','off');
        set(p(1),'FaceColor',cplus,'EdgeColor',cplus,...
            'FaceAlpha',alpha,'EdgeAlpha',alpha,'HandleVisibility','off');
        
        plot(mt_domain,mean_curr_mts(2,:),'Color',cmin,'LineWidth',2);
        p(2) = fill([mt_domain,fliplr(mt_domain)]',[mean_curr_mts(2,:)-std_curr_mts(2,:),fliplr(mean_curr_mts(2,:)+std_curr_mts(2,:))]',cmin,'HandleVisibility','off');
        set(p(2),'FaceColor',cmin,'EdgeColor',cmin,...
            'FaceAlpha',alpha,'EdgeAlpha',alpha,'HandleVisibility','off');
        ylim([-2,35])
        xlim([0,domain_width])

        
        %legend('PEO MTs','MEO MTs','Location', 'northwest');
        ylabel('MT Count')
        
        mean_curr_cargo = mean_pm_cargo(:,:,curr_time);
        std_curr_cargo = std_pm_cargo(:,:,curr_time);
                set(gca,'FontSize',10)
        if r ==5
           xlabel('Domain (\mum)','Interpreter','tex')
        end
        nexttile(rowLayout)
        plot(x_kden,mean_curr_cargo(1,:),'Color','b','LineWidth',2);
        hold on
        p(1) = fill([x_kden,fliplr(x_kden)]',[mean_curr_cargo(1,:)-std_curr_cargo(1,:),fliplr(mean_curr_cargo(1,:)+std_curr_cargo(1,:))]','b','HandleVisibility','off');
        set(p(1),'FaceColor','b','EdgeColor','b',...
            'FaceAlpha',alpha,'EdgeAlpha',alpha,'HandleVisibility','off');
        
        plot(x_kden,mean_curr_cargo(2,:),'Color','r','LineWidth',2);
        p(2) = fill([x_kden,fliplr(x_kden)]',[mean_curr_cargo(2,:)-std_curr_cargo(2,:),fliplr(mean_curr_cargo(2,:)+std_curr_cargo(2,:))]','r','HandleVisibility','off');
        set(p(2),'FaceColor','r','EdgeColor','r',...
            'FaceAlpha',alpha,'EdgeAlpha',alpha,'HandleVisibility','off');
        ylim([-0.005,0.05])
        xlim([0,domain_width])
        %legend('Plus Cargo','Minus Cargo','Location', 'northeast');
        ylabel('Cargo Density')
        set(gca,'FontSize',10)
        if r ==5
            xlabel('Domain (\mum)','Interpreter','tex')
        end
    
    
    % 3. Label the entire row container
    title(rowLayout, rowTitles{r}, 'FontSize', 12,'FontWeight','bold');
end