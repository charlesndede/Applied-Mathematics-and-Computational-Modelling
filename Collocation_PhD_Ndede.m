function Collocation_PhD_Ndede()
% COLLOCATION_PHD_NDEDE
% Numerical solution of a coupled nonlinear boundary-value problem using
% MATLAB's bvp4c collocation solver.
%
% Research code supplied by the author. The equations are transcribed from
% the provided appendix; the mathematical model and boundary conditions
% should be checked against the thesis before research reuse.

    clc;
    close all;

    %% Flow and transport parameters
    Re      = 3.5;      % Reynolds number
    Rm      = 0.1;      % Magnetic Reynolds number (must be nonzero)
    M       = 0.0;      % Magnetic parameter
    Pr      = 6.9;      % Prandtl number
    R       = 0.1;      % Joule-heating parameter
    GrT     = 1.5;      % Thermal Grashof number
    GrC     = 5.0;      % Mass Grashof number
    Sc      = 3.0;      % Schmidt number
    Sr      = 0.5;      % Soret number
    N       = 0.5;      % Model parameter (confirm definition)
    D       = 0.1;      % Model parameter (confirm definition)
    Nb      = 20.0;     % Brownian diffusion parameter
    B0      = 0.1;      % Magnetic-field parameter
    Nt      = 1.3;      % Thermophoretic diffusion parameter
    epsilon = 1.0e-6;   % Variable-property parameter

    %% Initial mesh and solver options
    numberOfMeshPoints = 100;
    etaSpan = linspace(1.0e-2, 1.0, numberOfMeshPoints);

    initialGuess = bvpinit(etaSpan, @initial_guess);
    options = bvpset('Stats', 'off', ...
                     'RelTol', 1.0e-8, ...
                     'AbsTol', 1.0e-8);

    %% Parameter study: Brownian diffusion parameter Nb
    numberOfProfiles = 3;
    lineStyles = {'b-', 'r--', 'k:'};

    for j = 1:numberOfProfiles

        % Solve the boundary-value problem
        sol = bvp4c(@ode_system, @boundary_conditions, ...
                    initialGuess, options);

        % Evaluate solution on the solver mesh
        eta = sol.x;
        F       = sol.y(1, :);
        Theta   = sol.y(5, :);
        phi     = sol.y(7, :);
        H       = sol.y(9, :);

        % Output quantities: retain the extraction convention in the
        % supplied appendix pending confirmation from the thesis.
        CfRe = sol.y(3, end-1);
        Nu   = sol.y(6, end-1);
        Sh   = -sol.y(8, end-1);

        %% Plot profiles
        flowVariables = [F(:), Theta(:), phi(:), H(:)];

        profileLabels = { ...
            'Velocity, f(\eta)', ...
            'Temperature, \theta(\eta)', ...
            'Concentration, \phi(\eta)', ...
            'Magnetic induction, H(\eta)'};

        for i = 1:size(flowVariables, 2)
            figure(i);
            hold on;
            plot(eta, flowVariables(:, i), lineStyles{j}, ...
                 'LineWidth', 1.4, ...
                 'DisplayName', sprintf('Nb = %.1f', Nb));
            xlabel('\eta');
            ylabel(profileLabels{i});
            legend('Location', 'best');
            grid on;
            axis tight;
            hold off;
        end

        %% Display engineering quantities
        fprintf('Nb = %.2f: ', Nb);
        fprintf('CfRe = %.6f, Nu = %.6f, Sh = %.6f\n', ...
                CfRe, Nu, Sh);

        % Use the current solution as the next initial guess (continuation).
        initialGuess = bvpinit(sol.x, sol.y);

        % Increment Brownian diffusion parameter
        Nb = Nb + 5.0;
    end

    %% Nested function: system of eleven first-order ODEs
    function dydeta = ode_system(eta, y)

        dydeta = zeros(11, 1);

        % First-order definitions
        dydeta(1) = y(2);
        dydeta(2) = y(3);
        dydeta(3) = y(4);

        dydeta(5) = y(6);
        dydeta(7) = y(8);
        dydeta(9) = y(10);
        dydeta(10) = y(11);

        % Energy equation is evaluated before the momentum equation because
        % the supplied momentum equation contains dydeta(6).
        dydeta(6) = ( ...
            y(6) ...
            - (2.0 / eta) * y(1) * y(6) ...
            - (2.0 * epsilon / (eta * Pr * Re)) * y(6)^2 ...
            - (eta * R / 2.0) * ...
              (-y(9) * y(2) + (2.0 * D / eta + y(10)) * y(1))^2 ...
            - (2.0 / eta) * (Nb * y(8) * y(6) + Nt * y(6)^2) ...
            ) / ((2.0 / (eta * Pr * Re)) * (1.0 + epsilon * y(5)));

        % Momentum equation
        dydeta(4) = ( ...
            y(4) ...
            + (1.0 / eta) * (3.0 * y(3) - 2.0 * y(1) * y(4)) ...
            - (2.0 * epsilon / (eta * Re)) * ...
              (2.0 * y(6) * y(4) + dydeta(6) * y(3)) ...
            - (4.0 / (eta^5 * Re^2)) * (GrT * y(6) + GrC * y(8)) ...
            - (6.0 * M / eta^2) * y(9) * y(2) ...
            + (2.0 * N / eta) * (y(9) * y(3) - y(1) * y(11)) * y(9) ...
            ) / ((2.0 / (eta * Re)) * (1.0 + epsilon * y(5)));

        % Concentration equation
        dydeta(8) = ( ...
            y(8) ...
            - (2.0 / eta) * y(1) * y(8) ...
            - (2.0 * Sr / eta) * dydeta(6) ...
            ) / (2.0 / (eta * Sc * Re));

        % Magnetic-induction equation
        dydeta(11) = ( ...
            y(10) ...
            + (eta / 2.0) * y(11) ...
            + y(2) * y(10) ...
            - y(1) * y(11) ...
            + (((y(10) + 2.0 * B0 / eta + y(10)) * y(1) ...
                 + (2.0 / (Rm * Re)) * y(11) - eta * y(10)) ...
                / (1.0 + 2.0 / eta^2 + y(2))) * y(3) ...
            - (2.0 * B0 / eta + y(10)) * y(2) ...
            + (B0 / eta - (2.0 / (eta^2 * Rm * Re)) * y(10)) ...
            ) / (1.0 / (Rm * Re));
    end

    %% Nested function: boundary conditions
    function res = boundary_conditions(ya, yb)

        % The computational interval is eta = 0.01 to eta = 1.
        % These conditions are transcribed from the supplied appendix.
        res = [ ...
            ya(1) - 1.0
            ya(5) - 0.0
            ya(7) - 1.0
            ya(9) - 0.0
            ya(10) - 0.0
            yb(2) - 0.0
            yb(3) - 0.0
            yb(6) - 0.0
            yb(8) - 0.0
            yb(10) - 0.0
            yb(11) - 0.0
            ];
    end

    %% Nested function: initial guess
    function yGuess = initial_guess(~)
        yGuess = zeros(11, 1);
    end
end
