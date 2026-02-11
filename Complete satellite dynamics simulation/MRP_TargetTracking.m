clear all
% This method attempts to simulate a regulator and target tracking problem 
% 

% Constants:

mrp_BN = [0.1, 0.2, -0.1]';
% insert list type equivalent
w_BN = deg2rad([30, 10, -20])';
% insert list type equivalent


K = 5;
P = 10 * eye(3);

I1 = 100;
I2 = 75;
I3 = 80;

I = diag([I1,I2,I3]); % 3x3 diag [kg*m^2]

% mode selector = false for tracking method and true for regulation method

mode = false;

% Simulation
t0 = 1;
h = 0.01;
time = 120;
tvec = linspace(0, time, time/h );
prev_t = 0;

mrp_history = zeros(length(tvec),3);
mrp_history(1,:) = mrp_BN';

omega_history = zeros(length(tvec),3);
omega_history(1,:) = w_BN'; 

% Initialiaze the target history vector
target_history = zeros(length(tvec),3); 
target_history(1,:) = target_attitude(0, mode)'; % store 1x3
% Initialiaze the target rates history vector
target_rate_history = zeros(length(tvec),3);
target_rate_history(1,:) = target_rate(0, mode)'; % store 1x3
% Initialiaze the attitude error history vector
error_history = zeros(length(tvec),3); 
error_history(1,:) = dcm_to_mrp(mrp_to_rotation_matrix(mrp_BN) * mrp_to_rotation_matrix(target_attitude(0, mode))')'; % store 1x3

 for t = 2 : length(tvec)
      ti = tvec(t);
      dt = ti - prev_t;
      prev_t = ti;
     sigma_RN = target_attitude(ti, mode); % output 3x1
     target_history(t,:) = sigma_RN'; % store 1x3
     sigma_BR = dcm_to_mrp(mrp_to_rotation_matrix(mrp_BN)*mrp_to_rotation_matrix(sigma_RN)');
     error_history(t,:) = sigma_BR'; % store 1x3
     omega_RN = target_rate(ti, mode);
     target_rate_history(t,:) = omega_RN;
     omega_RN_dot = target_rate_rate(ti, dt, mode);
     omega_BR = w_BN - omega_RN;

     % Euler step

     mrp_BN = mrp_BN + mrp_dot(mrp_BN, w_BN) * dt;
     w_BN = w_BN + omegaDot(ti, dt, mrp_BN, w_BN, mode, K, P, I) * dt;
      if (norm(mrp_BN)>1)
     %if ((mrp_BN' * mrp_BN) > 1)
         mrp_BN = shadow_set(mrp_BN);
     end

     mrp_history(t,:) = mrp_BN';
     omega_history(t,:) = w_BN';
     
     
 end
 mrp_norm = zeros(length(tvec),1);
 for i = 1 : length(mrp_history)
  mrp_norm(i) = norm(mrp_history(i,:));
 end

A = [tvec(:,2000),mrp_norm(2000,:)];
fprintf('Norm @ %d s: %f\n', A);
error_norm = zeros(length(tvec),1);
for i = 1 : length(error_history)
    error_norm(i) = sqrt(error_history(i,1)^2 + error_history(i,2)^2 + error_history(i,3)^2);
end
A = [tvec(:,2000),error_norm(2000,:)];
fprintf('Norm sigma_BR @ %d s: %f\n', A);
figure, 

% Plot for Attitude
figure(1);
plot(tvec', mrp_history(:,1), 'b', 'LineWidth', 2); hold on;
plot(tvec', target_history(:,1), 'b--', 'LineWidth', 2);
plot(tvec', mrp_history(:,2), 'r', 'LineWidth', 2);
plot(tvec', target_history(:,2), 'r--', 'LineWidth', 2);
plot(tvec', mrp_history(:,3), 'g', 'LineWidth', 2);
plot(tvec', target_history(:,3), 'g--', 'LineWidth', 2);
plot(tvec', mrp_norm, 'k', 'LineWidth', 2);

% Title with LaTeX formatting
title('$\textbf{Attitude Tracking Over Time}$', 'Interpreter', 'latex');

% Labels for x and y axes
xlabel('$\mathrm{Time} \, (s)$', 'Interpreter', 'latex');
ylabel('$\mathrm{MRP}$', 'Interpreter', 'latex');

% Legend with LaTeX formatting, larger font size, and bold font weight
lgd1 = legend('$\mathrm{MRP}_1$', '$\mathrm{Target}_1$', ...
              '$\mathrm{MRP}_2$', '$\mathrm{Target}_2$', ...
              '$\mathrm{MRP}_3$', '$\mathrm{Target}_3$', ...
              '$||\mathrm{MRP}||$', 'Interpreter', 'latex', 'Location', 'best');
set(lgd1, 'FontSize', 18, 'FontWeight', 'bold');

grid on;

% Plot for Rates
figure(2);
plot(tvec', omega_history(:,1), 'b', 'LineWidth', 2); hold on;
plot(tvec', target_rate_history(:,1), 'b--', 'LineWidth', 2);
plot(tvec', omega_history(:,2), 'r', 'LineWidth', 2);
plot(tvec', target_rate_history(:,2), 'r--', 'LineWidth', 2);
plot(tvec', omega_history(:,3), 'g', 'LineWidth', 2);
plot(tvec', target_rate_history(:,3), 'g--', 'LineWidth', 2);

% Title for Rates
title('$\textbf{Angular Rate Tracking}$', 'Interpreter', 'latex');

% Labels for x and y axes
xlabel('$\mathrm{Time} \, (s)$', 'Interpreter', 'latex');
ylabel('$\omega \, (\mathrm{rad/s})$', 'Interpreter', 'latex');

% Legend for Rates with larger font size and bold font weight
lgd2 = legend('$\omega_1$', '$\mathrm{Target Rate}_1$', ...
              '$\omega_2$', '$\mathrm{Target Rate}_2$', ...
              '$\omega_3$', '$\mathrm{Target Rate}_3$', ...
              'Interpreter', 'latex', 'Location', 'best');
set(lgd2, 'FontSize', 18, 'FontWeight', 'bold');

grid on;

% Functions 

% Sistem's differential equations:

function sigma_dot = mrp_dot(sigma, omega)
    sigma_dot = 0.25 * ((1 - sigma' * sigma) * eye(3) + 2 * skew(sigma) + 2 * (sigma * sigma')) * omega;
end

function u = control(t, dt, mrp, omega, mode, K, P, I)

    sigma_RN = target_attitude(t, mode);
    sigma_BR = dcm_to_mrp(mrp_to_rotation_matrix(mrp) * mrp_to_rotation_matrix(sigma_RN)');
    omega_RN = target_rate(t, mode);
    omega_RN_dot = target_rate_rate(t, dt, mode);
    DCM_BR = mrp_to_rotation_matrix(sigma_BR);
    omega_RN_body_frame = DCM_BR * omega_RN;
    omega_RN_dot_body_frame = DCM_BR * omega_RN_dot;
    omega_BR = omega - omega_RN_body_frame;

    % Control law:
    % -K*mrp_BR - P * omega_BR + I * (omega_RN_dot - omega_BN X omega_RN) +
    % omega_BN X I * omega_BN
    % In order for the operation to work, the terms outside of the body
    % frame should be transformed. Namely: omega_RN and its derivative.

    u = -K * sigma_BR - P * omega_BR + I*((omega_RN_dot_body_frame - cross(omega,omega_RN_body_frame))) + cross(omega,(I * omega));
   % u = - K* sigma_BR - P * omega_BR;
  
end

function omega_dot = omegaDot(t, dt, sigma, omega, mode, K, P, I)
    u = control(t, dt, sigma, omega, mode, K, P, I);

    % The dynamical model is:
    % I * omega_dot = - omega x I * omega + L

    omega_dot = I\(-cross(omega, I * omega) + u);
end

% Tools and Utilities

function [M] = skew(vect)
% A fucntion that returns the skew-symmetric matrix form of a 3x1 vector
    M = [0, -vect(3), vect(2);
        vect(3), 0, -vect(1);
        -vect(2), vect(1), 0];
    
end

function DCM = mrp_to_rotation_matrix(sigma)
% Returns the DCM for the given MRP[3x1] vector 

    sigma1 = sigma(1);
    sigma2 = sigma(2);
    sigma3 = sigma(3);
    
    d1 = sigma'*sigma;
    S = 1-d1;
    d = (1+d1)*(1+d1);
    DCM(1,1) = 4*(2*sigma1*sigma1-d1)+S*S;
    DCM(1,2) = 8*sigma1*sigma2+4*sigma3*S;
    DCM(1,3) = 8*sigma1*sigma3-4*sigma2*S;
    DCM(2,1) = 8*sigma2*sigma1-4*sigma3*S;
    DCM(2,2) = 4*(2*sigma2*sigma2-d1)+S*S;
    DCM(2,3) = 8*sigma2*sigma3+4*sigma1*S;
    DCM(3,1) = 8*sigma3*sigma1+4*sigma2*S;
    DCM(3,2) = 8*sigma3*sigma2-4*sigma1*S;
    DCM(3,3) = 4*(2*sigma3*sigma3-d1)+S*S;
    DCM = DCM/d;

end

function MRP = dcm_to_mrp(DCM)
% Returns a [3x1]MRP vector for the given DCM

    zeta = sqrt(trace(DCM)+1);
    den = 1/(zeta*(zeta+2));
    off = [DCM(2,3)-DCM(3,2);
           DCM(3,1)-DCM(1,3);
           DCM(1,2)-DCM(2,1)];
    MRP = den*off;
end

function MRP = shadow_set(sigma)
% Function that switches the MRP set to it's symmetrically opposed set (shadow set)

MRP = -sigma / (sigma'*sigma);

end

function MRP = target_attitude(time, mode)
% Calculates the time varrying reference attitude frame as sigma_RN
    if mode
        MRP = [0; 0; 0];
        % Return the unit MRP as target attitude 
    else

        f = 0.05;
        s1 = 0.2 * sin(f * time);
        s2 = 0.3 * cos(f * time);
        s3 = -0.3 * sin(f * time);
    
        MRP = [s1; s2; s3];
    end
end

function omega = target_rate(time, mode)
% Calculates the target angular velocity analitically
% -Calculates the inertial derivative of the MRP and then solves for omega 
%  from the kinematical differential equation.

    if mode 
        omega = [0; 0; 0];
        % Return omega zero vector as target attitude 
    else 

        % -Use sigma_RN_dot, namely: what is the target/reference
        %  angular velocity for which we have the time varrying 
        %  reference MRP rates.
    
        f = 0.05;
        s1_dot = 0.2 * f * cos(f * time);
        s2_dot = -0.3 * f * sin(f * time);
        s3_dot = -0.3 * f * cos(f * time);
    
        sigma_dot = [s1_dot; s2_dot; s3_dot];
        sigma = target_attitude(time, mode);
        B = mrp_trans_matrix(sigma);
        
        omega = 4*(inv(B)*sigma_dot);
    end
end

function omega_dot = target_rate_rate(time, dt, mode)
    % Analytical derivation of the target angular acceleration / target
    % angular velocity rate.

    if mode 
        omega_dot = [0; 0; 0];
    else
        omega1 = target_rate(time, mode);
        omega2 = target_rate(time - dt, mode);
        omega_dot = (omega1-omega2)/(dt);
    end
end

function B = mrp_trans_matrix(sigma)
    % Returns the MRP kinematic transformation matrix for the differential 
    % equation.
    s1 = sigma(1);
    s2 = sigma(2);
    s3 = sigma(3);

    S = sigma'*sigma;
    B(1,1) = 1-S+2*s1*s1;
    B(1,2) = 2*(s1*s2-s3);
    B(1,3) = 2*(s1*s3+s2);
    B(2,1) = 2*(s2*s1+s3);
    B(2,2) = 1-S+2*s2*s2;
    B(2,3) = 2*(s2*s3-s1);
    B(3,1) = 2*(s3*s1-s2);
    B(3,2) = 2*(s3*s2+s1);
    B(3,3) = 1-S+2*s3*s3;

end


