function travelling_wave_animation
    num_masses = 500;
    total_mass = 5;
    tension_force = 10;
    string_length = 10;
    damping_coeff = 0; 

    dx = string_length/(num_masses+1);

    rho = total_mass/string_length;  
    wavespeed = sqrt(tension_force/rho);
    pulse_width = 1;
    pulse_height = 0.5;

    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);

    Uf_func = @(t_in) b_spline_pulse(t_in,pulse_width,pulse_height);
    dUfdt_func = @(t_in) b_spline_pulse_derivative(t_in,pulse_width,pulse_height);

    %generate the struct
    string_params = struct();
    string_params.n = num_masses;
    string_params.M = total_mass;
    string_params.Uf_func = Uf_func;
    string_params.dUfdt_func = dUfdt_func;
    string_params.Tf = tension_force;
    string_params.L = string_length;
    string_params.c = damping_coeff;
    string_params.dx = dx;

    Fehlberg = struct();
    Fehlberg.C = [0, 1/4, 3/8, 12/13, 1, 1/2];
    Fehlberg.B = [16/135, 0, 6656/12825, 28561/56430, -9/50, 2/55;...
    25/216, 0, 1408/2565, 2197/4104, -1/5, 0];
    Fehlberg.A = [0,0,0,0,0,0;...
    1/4, 0,0,0,0,0;...
    3/32, 9/32, 0,0,0,0;...
    1932/2197, -7200/2197, 7296/2197, 0,0,0;...
    439/216, -8, 3680/513, -845/4104, 0,0;...
    -8/27, 2, -3544/2565, 1859/4104, -11/40, 0];

    p = 5;                 
    error_desired = 1e-5;
    h_ref = 0.05;
    
    V0 = zeros(2*num_masses,1);
    tspan = [0 10]; 
    my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);
    [tlist,Vlist] = explicit_RK_variable_step_integration(my_rate_func,tspan,V0,h_ref,Fehlberg,p,error_desired);

    fps = 30;
    t_frames = tspan(1):1/fps:tspan(2);

    Ulist = interp1(tlist,Vlist(:,1:num_masses),t_frames);
    Ucurr = [zeros(length(t_frames),1), Ulist, Uf_func(t_frames)'];

    % animation
    fname = 'travelling_wave_animation.mp4';
    writerObj = VideoWriter(fname, 'MPEG-4');
    writerObj.FrameRate = fps;
    writerObj.Quality = 100;
    open(writerObj);

    fig1 = figure(1); clf;
    set(fig1,'units','pixels','position',[100 100 1440 1080]);
    hold on;
    xlabel('$x$ (-)','Interpreter','Latex', 'FontSize', 14);
    ylabel('$u$ (-)','Interpreter','Latex', 'FontSize', 14);
    title('Travelling Wave Animation', 'Interpreter','Latex', 'FontSize', 20);

    ymax = 1.5*pulse_height;

    xlim([0 string_length]);
    ylim([-ymax ymax]);

    string_plot = plot(xlist, Ucurr(1,:),'Linewidth', 1.5);
    tracking_line = plot([0 0],[-ymax ymax],'r-.','Linewidth', 1.5);

    legend([string_plot tracking_line], ...
        {'Simulated string', ...
         sprintf('Predicted pulse position ($c = %.2f$)',wavespeed)}, ...
        'Interpreter','latex','FontSize',14,'Location','northwest');

    for i = 1:length(t_frames)

        set(string_plot,'YData', Ucurr(i,:));
        %short blurb showing how to find x-coord of tracking line
        %x = x-coord of tracking line, t = current time
        %c = wave speed, w = pulse width (in time), L = string length
        x = string_length - wavespeed*t_frames(i) + 0.5*pulse_width*wavespeed;
        x = mod(x,2*string_length);
        if x > string_length
            x = (2*string_length) - x;
        end

        set(tracking_line,'XData',[x x]);
        drawnow;
        writeVideo(writerObj,getframe(fig1));
    end
    close(writerObj);
end 

% Different pulse functions and its derivatives

%triangle pulse function
%INPUTS:
%t: current time
%w: width of pulse (starts at t=0, ends at t=h)
%h: height of pulse
%OUTPUTS:
%res: pulse evaluated at t
function res = triangle_pulse(t,w,h)
    t = t*(2/w);
    res = 1-min(1*abs(t-1),1);
    res = h*res;
end

%triangle pulse function (derivative)
%INPUTS:
%t: current time
%w: width of pulse (starts at t=0, ends at t=h)
%h: height of pulse
%OUTPUTS:
%res: derivative of pulse evaluated at t
function res = triangle_pulse_derivative(t,w,h)
    t = t*(2/w);
    res = -sign(t-1).*(abs(t-1)<1);
    res = (2*h/w)*res;
end

%b-spline pulse function
%INPUTS:
%t: current time
%w: width of pulse (starts at t=0, ends at t=h)
%h: height of pulse
%OUTPUTS:
%res: pulse evaluated at t
function res = b_spline_pulse(t,w,h)
    t = 4*t/w;
    b3 = (0<=t).*(t<1).*(t.^3)/4;
    t = t-1;
    b2 = (0<=t).*(t<1).*(-3*t.^3+3*t.^2+3*t+1)/4;
    t = t-1;
    b1 = (0<=t).*(t<1).*(3*t.^3-6*t.^2+4)/4;
    t = t-1;
    b0 = (0<=t).*(t<1).*(-t.^3+3*t.^2-3*t+1)/4;
    res = h*(b0+b1+b2+b3);
end

%b-spline pulse function (derivative)
%INPUTS:
%t: current time
%w: width of pulse (starts at t=0, ends at t=h)
%h: height of pulse
%OUTPUTS:
%res: derivative of pulse evaluated at t
function res = b_spline_pulse_derivative(t,w,h)
    t = 4*t/w;
    b3 = (0<=t).*(t<1).*(3*t.^2)/4;
    t = t-1;
    b2 = (0<=t).*(t<1).*(-9*t.^2+6*t+3)/4;
    t = t-1;
    b1 = (0<=t).*(t<1).*(9*t.^2-12*t)/4;
    t = t-1;
    b0 = (0<=t).*(t<1).*(-3*t.^2+6*t-3)/4;
    res = (4*h/w)*(b0+b1+b2+b3);
end