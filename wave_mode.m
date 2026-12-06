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
    masses = [5 10 25 50];               
    figure();
    plot(x_pos,x_cont(x_pos), 'k', 'LineWidth',2); hold on;
    leg = {'Continuous (wave equation)'};

    for i = 1:length(masses)
        string_params.n = masses(i);
        string_params.dx = string_length/(masses(i)+1);
        [M_mat,K_mat] = construct_2nd_order_matrices(string_params);

        [Ur_mat,lambda_mat] = eig(K_mat,M_mat);
        [lambda,idx] = sort(diag(lambda_mat));
        omega_r = sqrt(lambda);
        Ur_mat = Ur_mat(:, idx);

        U_d = Ur_mat(:,mode); 
        n = masses(i);
        x_d = linspace(0,string_length,n+2);
        U_c = x_cont(x_d(2:end-1))';
        U_d = U_d*sign(U_d'*U_c);
        U_d = U_d*(norm(U_c)/norm(U_d));

        if n <= 10
        plot(x_d,[0;U_d;0],'-o','LineWidth',2,'MarkerSize',6);
        else
        plot(x_d,[0;U_d;0],'--','LineWidth',2);
        end
        leg{end+1} = sprintf('Discrete, $n = %d$',n);
        
    end
        xlabel('$x$ (-)','Interpreter','latex', 'FontSize', 16); 
        ylabel('$u$ (-)','Interpreter','latex', 'FontSize', 16);
        title('Mode Shape Comparison of Continuous vs. Discrete', 'Interpreter', 'Latex', 'FontSize', 20)
        legend(leg,'Interpreter', 'latex','Location','southeast','FontSize',12);
        set(gca,'TickLabelInterpreter','latex','FontSize',16);

    %semilogy
    
    % harmonics
    
end
