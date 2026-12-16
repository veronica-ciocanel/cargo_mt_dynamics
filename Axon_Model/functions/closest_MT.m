function [closest_MT_index,distance_to_closest_MT] =  closest_MT(MTs,nucs)
%find shortest distance between new nucleation points and set of MTs
nr_nucs = size(nucs,1);
nr_MTs = size(MTs,1);

mt_vec_noncat(1,:,:) = [MTs(:,1)';MTs(:,2)']-[MTs(:,3)';MTs(:,4)'];
mt_mat_noncat = mt_vec_noncat.*ones(nr_nucs,1,1);
mt_len_mat= sqrt(sum(mt_mat_noncat.^2,2));
mt_unit_mat = mt_mat_noncat./mt_len_mat;

repeated_cat_loc = nucs.*ones(1,1,nr_MTs);
repeated_mtpos_vec(1,:,:) = [MTs(:,3)';MTs(:,4)'];
repeated_mtpos = repeated_mtpos_vec.*ones(nr_nucs,1,1);
pnt_mat = repeated_cat_loc-repeated_mtpos;
pnt_mat_scaled = pnt_mat./mt_len_mat;

t_dist_new = dot(mt_unit_mat,pnt_mat_scaled,2); %find dot product between vectors
t_dist_new(t_dist_new<0) = 0;
t_dist_new(t_dist_new>1) = 1; %keep scale to finite MT vector
nearest_new = mt_mat_noncat.*t_dist_new; %shortest distance between MT and cargo
distance_new = sqrt(sum((nearest_new-pnt_mat).^2,2));
[distance_to_closest_MT,closest_MT_index] =  min(distance_new,[],3); %find number of closest MT
end