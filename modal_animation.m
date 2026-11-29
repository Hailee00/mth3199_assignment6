function modal_animation
    num_masses = 4;
    total_mass = 4;
    tension_force = 10;
    string_length = 10;
    damping_coeff = 0.3;

    dx = string_length/(num_masses+1);

    amplitude_Uf = 2;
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
    tspan = [0 30];

    %mypath1 = 'C:\Users\sbechu\OneDrive - Olin College of Engineering\Documents\GitHub\mth3199_assignment6\';

    for mode = 1:3
        omega = omega_r(mode);
        Ur = Ur_mat(:,mode);
        Ur = Ur/max(abs(Ur));

        Uf_func2 = @(t_in) amplitude_Uf*cos(omega*t_in);
        dUfdt_func2 = @(t_in) -omega*amplitude_Uf*sin(omega*t_in);

        string_params.Uf_func = Uf_func2;
        string_params.dUfdt_func = dUfdt_func2;

        my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);

        [tlist,Vlist] = explicit_RK_variable_step_integration(my_rate_func,tspan,V0,h_ref,Fehlberg,p,error_desired);
        Ulist = Vlist(:,1:num_masses);

        fname = ['mode_animation_',num2str(mode),'.mp4'];

        writerObj = VideoWriter(fname);
        open(writerObj);
        fig1 = figure(1);

        set(fig1,'units','pixels', 'position',[100 100 1440 720]);
        plot_lim = 1.1*max(abs(Ulist(:)));

        subplot(2,1,1);
        predicted = plot(xlist,zeros(size(xlist)), 'r-o','LineWidth', 1.5,'MarkerSize', 6);
        xlabel('x (-)');
        ylabel('y (-)');

        title(['Predicted Mode Shape',num2str(mode)]);

        xlim([0 string_length]);
        ylim([-plot_lim plot_lim]);

        %
        subplot(2,1,2);
        actual = plot(xlist,zeros(size(xlist)), 'bo.','LineWidth', 1.5,'MarkerSize', 6);

        xlabel('x (-)');
        ylabel('y (-)');

        title('Vibrating String');

        xlim([0 string_length]);
        ylim([-plot_lim plot_lim]);

        for i = 1:length(tlist)
            U_act = Ulist(i,:)';
            Uf = Uf_func(tlist(i));
            U_actual = [0;U_act;Uf];
            
            modal_amp = (Ur'*U_act)/(Ur'*Ur);
            U_predicted = modal_amp*Ur;
            U_mode = [0;U_predicted;0];

            subplot(2,1,1);
            set(predicted,'XData',xlist,'YData', U_mode);
            subplot(2,1,2);
            set(actual,'XData',xlist,'YData', U_actual);

            drawnow;
            current_frame = getframe(fig1);
            writeVideo(writerObj,current_frame);
        end

        close(writerObj);
        close(fig1);

    end
end 
