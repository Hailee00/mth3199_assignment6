function modal_animation
    num_masses = 4;
    total_mass = 4;
    tension_force = 10;
    string_length = 10;
    damping_coeff = 0.05; %0.3

    dx = string_length/(num_masses+1);

    amplitude_Uf = 0.5;%2
    omega_Uf = 2;

    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);
    
    Uf_func = @(t_in) amplitude_Uf*cos(omega_Uf*t_in);
    dUfdt_func = @(t_in) -omega_Uf*amplitude_Uf*sin(omega_Uf*t_in);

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

    [M_mat,K_mat] = construct_2nd_order_matrices(string_params);
    %Use MATLAB to solve the generalized eigenvalue problem
    [Ur_mat,lambda_mat] = eig(K_mat,M_mat);
    
    [lambda,idx] = sort((diag(lambda_mat)));
    omega_r = sqrt(lambda);
    Ur_mat = Ur_mat(:, idx);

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

    U0 = zeros(num_masses,1);
    dUdt0 = zeros(num_masses,1);
    V0 = [U0;dUdt0];
    tspan = [0 60];

    %uniform frame rate
    fps = 30;
    t_frames = tspan(1):1/fps:tspan(2);

    %mypath1 = 'C:\Users\sbechu\OneDrive - Olin College of Engineering\Documents\GitHub\mth3199_assignment6\';

    for mode = 1:3
        omega = omega_r(mode);
        Ur = Ur_mat(:,mode);
        Ur = Ur/max(abs(Ur));

        [~,k] = max(abs(Ur));
        Ur = Ur*sign(Ur(k));

        Uf_func2 = @(t_in) amplitude_Uf*cos(omega*t_in);
        dUfdt_func2 = @(t_in) -omega*amplitude_Uf*sin(omega*t_in);

        string_params.Uf_func = Uf_func2;
        string_params.dUfdt_func = dUfdt_func2;

        my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);

        [tlist,Vlist] = explicit_RK_variable_step_integration(my_rate_func,tspan,V0,h_ref,Fehlberg,p,error_desired);
        % Ulist = Vlist(:,1:num_masses);
        Ulist = interp1(tlist, Vlist(:,1:num_masses), t_frames);
        U_mode = [0; Ur*max(abs(Ulist(:))); 0];

        fname = ['mode_animation_',num2str(mode),'.mp4'];

        writerObj = VideoWriter(fname, 'MPEG-4');
        writerObj.FrameRate = 2*fps;
        writerObj.Quality = 100;
        open(writerObj);
        
        fig1 = figure(1);clf

        set(fig1,'units','pixels', 'position',[100 100 1440 720]);
        plot_lim = 1.1*max(max(abs(Ulist(:))), amplitude_Uf);
        
        %simulation
        ax1 = subplot(2,1,1);
        actual = plot(xlist,zeros(size(xlist)),'b-o','LineWidth',1.5, ...
                      'MarkerSize',6,'MarkerFaceColor','b');
        legend(actual,{'Simulated string'},'Interpreter','latex','Location','northeast');
        xlim([0 string_length]);
        ylim([-plot_lim plot_lim]);
        set(ax1,'XLimMode','manual','YLimMode','manual', ...
                'TickLabelInterpreter','latex','FontSize',14);
        xlabel(ax1,'$x$ (-)','Interpreter','latex');
        ylabel(ax1,'$u$ (-)','Interpreter','latex');
        title(ax1,sprintf('Vibrating String Driven at $\\omega_{%d} = %.3f$ (rad/s)',mode,omega), ...
              'Interpreter','latex');
        grid(ax1,'on');

        ax2 = subplot(2,1,2);
        predicted = plot(xlist,U_mode,'r-o','LineWidth',1.5, ...
                         'MarkerSize',6,'MarkerFaceColor','r');
        legend(predicted,{'Predicted mode shape'},'Interpreter','latex','Location','northeast'); 
        xlim([0 string_length]);
        ylim([-plot_lim plot_lim]);

        set(ax2,'XLimMode','manual','YLimMode','manual', ...
                'TickLabelInterpreter','latex','FontSize',14);
        xlabel(ax2,'$x$ (-)','Interpreter','latex');
        ylabel(ax2,'$u$ (-)','Interpreter','latex');
        title(ax2,sprintf('Predicted Mode Shape %d (Eigenvector)',mode),'Interpreter','latex');
        grid(ax2,'on');

        for i = 1:length(t_frames)
            U_act = Ulist(i,:)';
            Uf = Uf_func2(t_frames(i));
            set(actual,'XData',xlist,'YData',[0; U_act; Uf]);
            drawnow;
            writeVideo(writerObj,getframe(fig1));
        end
        
        close(writerObj);
        close(fig1);

    end
end 
