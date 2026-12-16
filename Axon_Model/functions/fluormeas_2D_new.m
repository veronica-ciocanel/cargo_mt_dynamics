function [fl,xleftwindow_new,xrightwindow_new,yleftwindow_new,yrightwindow_new] = fluormeas_2D_new(xmin, xplus, ymin, yplus,MTangle, t, xminconv,xplusconv,xleftwindow_old,xrightwindow_old,yleftwindow_old,yrightwindow_old,death_count)

xleftwindow_new = xleftwindow_old;
xrightwindow_new = xrightwindow_old;
yleftwindow_new = yleftwindow_old;
yrightwindow_new = yrightwindow_old;
if isempty(xmin) || isempty(xplus)
    xleftwindow_new = 0;
    xrightwindow_new = 0;
    fl = 0;
    return;
end

plus_end_out = find(abs(MTangle)<=90);
min_end_out = find(abs(MTangle)>90);

%wrong values? xplusconv and xminconv are not correct after conversion
%window is calculated
plus_inside_right_temp = intersect(find(xplus(:,t+1)<xplusconv),plus_end_out);
min_inside_right_temp = intersect(find(xmin(:,t+1)<xplusconv),min_end_out);
min_inside_left_temp = intersect(find(xmin(:,t+1)>xminconv),plus_end_out);
plus_inside_left_temp = intersect(find(xplus(:,t+1)>xminconv),min_end_out);

if t+1 == 1
    plus_inside_right = plus_inside_right_temp;
    min_inside_right = min_inside_right_temp;
    min_inside_left = min_inside_left_temp;
    plus_inside_left = plus_inside_left_temp;
else
    
    plus_inside_right = intersect(find(xplus(:,t+1)<xrightwindow_old),plus_end_out);
    min_inside_right = intersect(find(xmin(:,t+1)<xrightwindow_old),min_end_out);  
    min_inside_left = intersect(find(xmin(:,t+1)>xleftwindow_old),plus_end_out);
    plus_inside_left = intersect(find(xplus(:,t+1)>xleftwindow_old),min_end_out);
    
end

xleftwindow_new(min_inside_left) = xmin(min_inside_left,t+1);
xleftwindow_new(plus_inside_left) = xplus(plus_inside_left,t+1);
xrightwindow_new(plus_inside_right) = xplus(plus_inside_right,t+1);
xrightwindow_new(min_inside_right) = xmin(min_inside_right,t+1);

yleftwindow_new(min_inside_left) = ymin(min_inside_left,t+1);
yleftwindow_new(plus_inside_left) = yplus(plus_inside_left,t+1);
yrightwindow_new(plus_inside_right) = yplus(plus_inside_right,t+1);
yrightwindow_new(min_inside_right) = ymin(min_inside_right,t+1);

findswitch_pm = find(xrightwindow_new - xleftwindow_new<-1e-5); % special case: minus end grew while plus end catastrophed,...
% so plus end catastrophed through the minus end window;

plus_outside_right_temp = find(xplus(:,t+1)>xplusconv); 
min_outside_right_temp = find(xmin(:,t+1) > xplusconv); 
plus_outside_left_temp = find(xplus(:,t+1)<xminconv); 
min_outside_left_temp = find(xmin(:,t+1) < xminconv); 

mtoutside_right = intersect(min_outside_right_temp,plus_outside_right_temp);
mtoutside_left = intersect(min_outside_left_temp,plus_outside_left_temp);

mtoutside = union(mtoutside_right,mtoutside_left);

if ~isempty(mtoutside)
    xleftwindow_new(mtoutside) = 0; 
    xrightwindow_new(mtoutside) = 0; 
    yleftwindow_new(mtoutside) = 0; 
    yrightwindow_new(mtoutside) = 0; 
end

if ~isempty(findswitch_pm)
    xleftwindow_new(findswitch_pm) = 0;
    xrightwindow_new(findswitch_pm)=0;
    yleftwindow_new(findswitch_pm) = 0;
    yrightwindow_new(findswitch_pm)=0;
end


[rows_cat_mininside_right,~,~]= find(death_count(min_inside_right,:) == 1);
[rows_cat_mininside_left,~,~]= find(death_count(min_inside_left,:) == 1);
[rows_cat_plusinside_right,~,~]=find(death_count(plus_inside_right,:) == 1);
[rows_cat_plusinside_left,~,~]=find(death_count(plus_inside_left,:) == 1);

rows_cat_mininside = union(rows_cat_mininside_right,rows_cat_mininside_left);
rows_cat_plusinside = union(rows_cat_plusinside_right,rows_cat_plusinside_left);

if ~isempty(rows_cat_mininside) %has this mt died?
    xleftwindow_new(unique(rows_cat_mininside))  = 0;
    xrightwindow_new(unique(rows_cat_mininside))  = 0;
    yleftwindow_new(unique(rows_cat_mininside))  = 0;
    yrightwindow_new(unique(rows_cat_mininside))  = 0;
elseif ~isempty(rows_cat_plusinside)
    xrightwindow_new(unique(rows_cat_plusinside))  = 0;
    xleftwindow_new(unique(rows_cat_plusinside))  = 0;
    yrightwindow_new(unique(rows_cat_plusinside))  = 0;
    yleftwindow_new(unique(rows_cat_plusinside))  = 0;
end

lengthwindow = vecnorm([xrightwindow_new,yrightwindow_new]-[xleftwindow_new,yleftwindow_new],2,2);


fl = sum(lengthwindow);
end
