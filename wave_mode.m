function wave_mode()
    total_mass = 4;
    tension_force = 10;
    string_length = 10;

    rho = total_mass/string_length;
    wave_speed = sqrt(tension_force/rho);      

    mode = 3;                                
    omega_cont_n = wave_speed*pi*mode/string_length;

    %generate the struct
    string_params = struct();
    string_params.M = total_mass;
    string_params.Tf = tension_force;
    string_params.L = string_length;

    x_pos = linspace(0,string_length,1000);
    x_cont = @(x) sin(mode*pi*x/string_length);  

    % continuous mode shape v discrete approx
    masses = [5 25 50];               
    figure();

    for i = 1:length(masses)
        string_params.n = masses(i);
        string_params.dx = string_length/(masses(i)+1);
        [M_mat,K_mat] = construct_2nd_order_matrices(string_params);

        [Ur_mat,lambda_mat] = eig(K_mat,M_mat);
        [lambda,idx] = sort(diag(lambda_mat));
        omega_r = sqrt(lambda);
        Ur_mat = Ur_mat(:, idx);

        U_d = Ur_mat(:,mode);  
        
        plot(x_pos,x_cont(x_pos)); hold on;
        % finish discrete part
        
        xlabel('$x$ (-)','Interpreter','Latex', 'FontSize', 14'); 
        ylabel('$u$ (-)','Interpreter','Latex', 'FontSize', 14');
        %legend('continuous','discrete','Location','best');
    end

    %semilogy
    
    % harmonics
    
end
