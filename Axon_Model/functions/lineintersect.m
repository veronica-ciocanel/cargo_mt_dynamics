function [xint, yint, indices] = lineintersect(L1x1,L1y1,L1x2,L1y2,L2x1,L2y1,L2x2,L2y2)
%line segment intersect parameters
    u = ((L1x1-L2x1).*(L1y1-L1y2) - (L1y1-L2y1).*(L1x1-L1x2))./ ((L1x1-L1x2).*(L2y1-L2y2)-(L1y1-L1y2).*(L2x1-L2x2));
    t = ((L1x1-L2x1).*(L2y1-L2y2) - (L1y1-L2y1).*(L2x1-L2x2))./ ((L1x1-L1x2).*(L2y1-L2y2)-(L1y1-L1y2).*(L2x1-L2x2));

    indices = find(((u>=0).*(u<=1.0).*(t>=0).*(t<=1.0))==1);
    xint = ((L2x1(indices) + u(indices).*(L2x2(indices)-L2x1(indices))) + (L1x1(indices) + t(indices).* (L1x2(indices)-L1x1(indices)))) / 2; 
    yint = ((L2y1(indices) + u(indices).*(L2y2(indices)-L2y1(indices))) + (L1y1(indices) + t(indices).* (L1y2(indices)-L1y1(indices)))) / 2;
end