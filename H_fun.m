function H = H_fun(x)
% Output Jacobian
    dXi = x(4)-x(1);
    dEta = x(5)-x(2);
    r = hypot(dXi ,dEta);

    H = [ dEta/r^2 -dXi/r^2 -1 -dEta/r^2 dXi/r^2 0
         -dXi/r -dEta/r 0 dXi/r dEta/r 0
          dEta/r^2 -dXi/r^2 0 -dEta/r^2 dXi/r^2 -1
          0 0 0 1 0 0
          0 0 0 0 1 0];
end
