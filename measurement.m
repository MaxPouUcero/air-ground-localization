function y = measurement(x)
    dXi = x(4,:)-x(1,:); dEta = x(5,:)-x(2,:); r = hypot(dXi ,dEta);
    y = [atan2(dEta ,dXi)-x(3,:); r; atan2(-dEta ,-dXi)-x(6,:); x(4,:); x(5,:)];
end
