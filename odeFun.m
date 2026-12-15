function xNext = odeFun(x,L,u,dt ,disturbance)

    nMC = size(x,2);
    xNext = zeros(size(x));

    options = odeset('RelTol',1e-11,'AbsTol',1e-12);

    for i = 1:nMC

        % Nonlinear dynamics with constant disturbance
        f = @(t,x) nonlinearDynamics(t,x,u,L,disturbance(:,i));

        % Integrate over one time step
        [~,xSim] = ode45(f,[0 dt],x(:,i),options);

        xNext(:,i) = xSim(end ,:)';

    end
end


function xdot = nonlinearDynamics(~,x,u,L,w)

    xdot = [u(1)*cos(x(3));
            u(1)*sin(x(3));
            u(1)*tan(u(2))/L;
            u(3)*cos(x(6));
            u(3)*sin(x(6));
            u(4)];

    xdot = xdot + w;

end
