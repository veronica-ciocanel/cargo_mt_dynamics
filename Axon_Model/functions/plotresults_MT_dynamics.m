%% Plot basic diagnostics for one simulation run
% This script runs in the workspace created by MT_axon_exec.m.
% Set savefigs to true in the workspace to save PNG files in the current folder.
if ~exist('savefigs','var')
    savefigs = false;
end

%% MT lengths over time
figure('Color','w','Name','MT lengths');
ax = axes;
hold(ax,'on');

time = timevec(:)';
mean_length = mean(leng_mt,1);
length_std = std(leng_mt,0,1);
plot(ax,time,leng_mt','Color',[0.75 0.75 0.75], ...
    'HandleVisibility','off');
fill(ax,[time fliplr(time)], ...
    [mean_length-length_std fliplr(mean_length+length_std)], ...
    [0.2 0.45 0.75],'FaceAlpha',0.18,'EdgeColor','none', ...
    'HandleVisibility','off');
plot(ax,time,mean_length,'Color',[0.2 0.45 0.75],'LineWidth',2, ...
    'DisplayName','Mean MT length');
yline(ax,L_star,'--','Target length','DisplayName','Target length');
xlabel(ax,'Time (minutes)');
ylabel(ax,'MT length (micrometers)');
title(ax,'MT lengths');
legend(ax,'Location','best');
set(ax,'FontSize',14);
if savefigs
    saveas(gcf,'mt_lengths.png');
end

%% Plus- and minus-end growth speeds after burn-in
% Growth distances are measured along each MT, so these speeds do not
% depend on the MT's orientation in the simulation domain.
figure('Color','w','Name','Growth speeds');
burnin_index = find(time >= burnin,1,'first');

if isempty(burnin_index) || burnin_index == numel(time)
    ax = axes;
    axis(ax,'off');
    text(ax,0.5,0.5,'No post-burn-in time steps to plot', ...
        'HorizontalAlignment','center');
else
    time_steps = diff(time(burnin_index:end));
    plus_growth_speed = distplusvec_grow_mat(:,burnin_index+1:end) ./ time_steps;
    minus_growth_speed = distminusvec_grow_mat(:,burnin_index+1:end) ./ time_steps;
    plus_growth_speed = plus_growth_speed(plus_growth_speed > 0);
    minus_growth_speed = minus_growth_speed(minus_growth_speed > 0);

    subplot(1,2,1);
    if isempty(plus_growth_speed)
        axis off;
        text(0.5,0.5,'No plus-end growth after burn-in', ...
            'HorizontalAlignment','center');
    else
        histogram(plus_growth_speed,40,'Normalization','pdf');
        hold on;
        xline(mean(plus_growth_speed),'--', ...
            sprintf('Mean %.2f',mean(plus_growth_speed)));
        xlabel('Plus-end growth speed (micrometers/minute)');
        ylabel('Probability density');
        title('Plus-end growth');
    end

    subplot(1,2,2);
    if isempty(minus_growth_speed)
        axis off;
        text(0.5,0.5,'No minus-end growth after burn-in', ...
            'HorizontalAlignment','center');
    else
        histogram(minus_growth_speed,40,'Normalization','pdf');
        hold on;
        xline(mean(minus_growth_speed),'--', ...
            sprintf('Mean %.2f',mean(minus_growth_speed)));
        xlabel('Minus-end growth speed (micrometers/minute)');
        ylabel('Probability density');
        title('Minus-end growth');
    end
end
if savefigs
    saveas(gcf,'growth_speeds.png');
end

%% Tubulin balance over time
figure('Color','w','Name','Tubulin balance');
ax = axes;
hold(ax,'on');
plot(ax,time,tub_free,'LineWidth',1.5);
plot(ax,time,tub_unavailable,'LineWidth',1.5);
plot(ax,time,sum(tub_mt,1),'LineWidth',1.5);
yline(ax,max_tubulin,'k--','Total tubulin');
xlabel(ax,'Time (minutes)');
ylabel(ax,'Tubulin amount (micrometers)');
title(ax,'Tubulin pool');
legend(ax,'Available','Temporarily unavailable','In MTs', ...
    'Total tubulin','Location','best');
set(ax,'FontSize',14);
if savefigs
    saveas(gcf,'tubulin_balance.png');
end

%% Population growth state and overall alignment
figure('Color','w','Name','Population state and alignment');

subplot(2,1,1);
plot(time,pi_g(:)' ./ nr_MTs,'LineWidth',1.5);
xlabel('Time (minutes)');
ylabel('Fraction of plus ends');
title('Plus ends in growth phase');
ylim([0 1]);
set(gca,'FontSize',14);

subplot(2,1,2);
plot(time,s_test_2D(:)','LineWidth',1.5);
xlabel('Time (minutes)');
ylabel('Alignment');
title('Global filament alignment');
ylim([0 1]);
set(gca,'FontSize',14);
if savefigs
    saveas(gcf,'population_state_and_alignment.png');
end

%% Fraction of PEO vs MEO Mts
figure('Color','w','Name','MT Polarity');
ax = axes;
hold(ax,'on');
plot(ax,time,plus_end_out_count ./ nr_MTs,'LineWidth',1.5);
plot(ax,time,minus_end_out_count ./ nr_MTs,'LineWidth',1.5);
xlabel(ax,'Time (minutes)');
ylabel(ax,'Fraction of MTs');
title(ax,'Fraction of MTs with PEO vs MEO polarity');
legend(ax,'PEO','MEO','Location','best');
ylim(ax,[0 1]);
set(ax,'FontSize',14);
if savefigs
    saveas(gcf,'mt_polarity.png');
end
