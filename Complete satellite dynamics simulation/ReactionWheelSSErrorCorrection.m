clear all
%-------------------------------------------------------------------
% This method simulates the dynamcis of a CubeSat-like satellite structure
% emplying a nonlinear control method based on a Lyapunov stabillity
% assessment. The attitude description is done in terms of Modified
% Rodrigues Parameters(MRP) which need to be flipped to an alternative 
% "shadow set" whenever their norm surpasses the unit sphere.
% An error integration method and a saturated control strategy has been
% implemented such that the steady state error is reduced to zero and
% the requested control torque remains withing actuation bounds.
% ------------------------------------------------------------------

% === Constants ===

mrp_BN = [0.5, 0.7, -0.5]';

w_BN = deg2rad([100, 70, -100])';
Omega_s = deg2rad([10, 20 ,-30])';

K = 0.0005;                     % Attitude gain
Ki = 100;                       % z integral error variable feedback gain
P = 0.0005 * eye(3);            % control torque feedback gain

L = [5e-5,-3e-5,2e-5]';
global sigma_BR_prev
sigma_BR_prev = zeros(3,1);
global z
z = zeros(3,1);

deltaL = [5e-5,-3e-5,2e-5]';
I1 = 0.0021;
I2 = 0.0023;
I3 = 0.0024;
I = diag([I1,I2,I3]);           % 3x3 diag [kg*m^2]

% Reaction wheel position vectors:

 BG1 = [1 0 0;0 1 0;0 0 1];
 BG2 = [0 -1 0;1 0 0;0 0 1];
 BG3 = [0 1 0;0 0 1;1 0 0];

BGall = [BG1,BG2,BG3];

% Reaction wheel inertia matrix

Iws = 1.764e-5;
Iwt = 7.64e-6;
Iwg = 7.64e-6;

% extract the gimbal frame vectors and add them up:

k = 1;
j = 2;
S = 0;
gs = zeros(1,3);
for i = 1:3
   S = S+Iwt*BGall(:,i+k)*BGall(:,i+k)'+Iwg*BGall(:,i+j)*BGall(:,i+j)';
   k = k+2;
   j = j+2;
end
I_RW = I+S;
%Gs = eye(3);
Gs = [1 0 0;0 1 0;0 0 1];

% u_max has been calculated specifially for a pololu microgear motor
u_max = 0.00086;                % Nm

% mode selector = false for tracking method and true for regulation method
mode = true;

%% === Simulation ===

t0 = 1;
h = 0.01;
time = 120;
tvec = linspace(0, time, time/h );
prev_t = 0;

mrp_history = zeros(length(tvec),3);
mrp_history(1,:) = mrp_BN';

omega_history = zeros(length(tvec),3);
omega_history(1,:) = w_BN'; 

u_vec = zeros(length(tvec),3);

% Initialiaze the target history vector
target_history = zeros(length(tvec),3); 
target_history(1,:) = target_attitude(0, mode)';                % store 1x3

% Initialiaze the target rates history vector
target_rate_history = zeros(length(tvec),3);
target_rate_history(1,:) = target_rate(0, mode)';               % store 1x3

% Initialiaze the target rates history vector
target_rate_rate_history = zeros(length(tvec),3);
target_rate_rate_history(1,:) = target_rate_rate(0,h, mode)';   % store 1x3

% Initialiaze the attitude error history vector
error_history = zeros(length(tvec),3); 
error_history(1,:) = dcm_to_mrp(mrp_to_rotation_matrix(mrp_BN) * mrp_to_rotation_matrix(target_attitude(0, mode))')'; % store 1x3

% Initialize the wheelspeed history vector
omega_s_history = zeros(length(tvec),3);
omega_s_history(1,:) = Omega_s;

% Integral error vector
z_int_vect = zeros(length(tvec),3);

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
     target_rate_rate_history(t,:) = omega_RN_dot;
     % Generate Laplace noise

     beta = 0;
     %beta = 0.0001;
     noise = beta * randn(3,1);
   
     % Set the initial values for relative angular velocity and positioning

     sigma_BR_init = zeros(3,1);
     if t == 2
         omega_BR_init = w_BN - omega_RN;
         sigma_BR_init = sigma_BR;
     end

     % Euler step
     [u,omega_dot] = omegaDot(ti, dt, mrp_BN, w_BN, mode, K, P, I_RW, Iws, L, deltaL, u_max, Gs, Omega_s, noise, Ki, sigma_BR_init, omega_BR_init);
        
     omega_s_dot = OmegaSDot(Iws, u, Gs, omega_dot)';
     
     % Integrate sigma_BN
     mrp_BN = mrp_BN + mrp_dot(mrp_BN, w_BN) * dt;

     % Integrate w_BN
     w_BN = w_BN + omega_dot * dt;

     % Integrate Omega_s
     Omega_s = Omega_s + omega_s_dot * dt;

     for i = 1:length(Omega_s)
         if abs(Omega_s(i)) >= 500
             Omega_s(i) = 0;
         end
     end
      if (norm(mrp_BN)>1)
         mrp_BN = shadow_set(mrp_BN);
     end

     mrp_history(t,:) = mrp_BN';
     omega_history(t,:) = w_BN';
     u_vec(t,:) = u';
     omega_s_history(t,:) = Omega_s';
     z_int_vect(t,:) = z';
 end

 mrp_norm = zeros(length(tvec),1);

 for i = 1 : length(mrp_history)
    mrp_norm(i) = norm(mrp_history(i,:));
 end


error_norm = zeros(length(tvec),1);
for i = 1 : length(error_history)
    error_norm(i) = sqrt(error_history(i,1)^2 + error_history(i,2)^2 + error_history(i,3)^2);
end
save('SimData.mat','omega_s_history',"omega_history","mrp_norm","error_norm","mrp_history","I_RW", "target_rate_rate_history", "target_rate_history", "z_int_vect","tvec")

figure, 

%% === Plots ===

% Plot for Attitude
figure(1);
plot(tvec', mrp_history(:,1), 'b', 'LineWidth', 2); hold on;
plot(tvec', target_history(:,1), 'b--', 'LineWidth', 2);
plot(tvec', mrp_history(:,2), 'r', 'LineWidth', 2);
plot(tvec', target_history(:,2), 'r--', 'LineWidth', 2);
plot(tvec', mrp_history(:,3), 'g', 'LineWidth', 2);
plot(tvec', target_history(:,3), 'g--', 'LineWidth', 2);
plot(tvec', error_norm, 'k', 'LineWidth', 2);

title('$\textbf{Attitude Tracking Over Time}$', 'Interpreter', 'latex');

xlabel('$\mathrm{Time} \, (s)$', 'Interpreter', 'latex');
ylabel('$\mathrm{MRP}$', 'Interpreter', 'latex');

lgd1 = legend('$\mathrm{MRP}_1$', '$\mathrm{Target}_1$', ...
              '$\mathrm{MRP}_2$', '$\mathrm{Target}_2$', ...
              '$\mathrm{MRP}_3$', '$\mathrm{Target}_3$', ...
              '$||\mathrm{MRP}||$', 'Interpreter', 'latex', 'Location', 'best');
set(lgd1, 'FontSize', 9, 'FontWeight', 'bold');

grid on;

% Plot for Rates
figure(2);
plot(tvec', omega_history(:,1), 'b', 'LineWidth', 2); hold on;
plot(tvec', target_rate_history(:,1), 'b--', 'LineWidth', 2);
plot(tvec', omega_history(:,2), 'r', 'LineWidth', 2);
plot(tvec', target_rate_history(:,2), 'r--', 'LineWidth', 2);
plot(tvec', omega_history(:,3), 'g', 'LineWidth', 2);
plot(tvec', target_rate_history(:,3), 'g--', 'LineWidth', 2);

title('$\textbf{Angular Rate Tracking}$', 'Interpreter', 'latex');

xlabel('$\mathrm{Time} \, (s)$', 'Interpreter', 'latex');
ylabel('$\omega \, (\mathrm{rad/s})$', 'Interpreter', 'latex');

lgd2 = legend('$\omega_1$', '$\mathrm{Target Rate}_1$', ...
              '$\omega_2$', '$\mathrm{Target Rate}_2$', ...
              '$\omega_3$', '$\mathrm{Target Rate}_3$', ...
              'Interpreter', 'latex', 'Location', 'best');
set(lgd2, 'FontSize', 9, 'FontWeight', 'bold');

grid on;

% Plot for control torques 
figure(3);
plot(tvec', u_vec(:,1), 'b', 'LineWidth', 2); hold on;
plot(tvec', u_vec(:,2), 'r', 'LineWidth', 2);
plot(tvec', u_vec(:,3), 'g', 'LineWidth', 2);

title('$\textbf{Control torqes}$', 'Interpreter', 'latex');

xlabel('$\mathrm{Time} \, (s)$', 'Interpreter', 'latex');
ylabel('$u , (\mathrm{Nm})$', 'Interpreter', 'latex');

lgd3 = legend('$u_1$', ...
              '$u_2$', ...
              '$u_3$', ...
              'Interpreter', 'latex', 'Location', 'best');
set(lgd3, 'FontSize', 9, 'FontWeight', 'bold');

grid on;

% Plot for Wheel speeds
figure(4);
plot(tvec', omega_s_history(:,1), 'b', 'LineWidth', 2); hold on;
plot(tvec', omega_s_history(:,2), 'r', 'LineWidth', 2);
plot(tvec', omega_s_history(:,3), 'g', 'LineWidth', 2);
grid on;

title('$\textbf{Reaction Wheel Speeds}$', 'Interpreter', 'latex');

xlabel('$\mathrm{Time} \, (s)$', 'Interpreter', 'latex');
ylabel('$\omega \, (\mathrm{rad/s})$', 'Interpreter', 'latex');

lgd4 = legend('$\Omega_{s1}$', ...
              '$\Omega_{s2}$', ...
              '$\Omega_{s3}$', ...
              'Interpreter', 'latex', 'Location', 'best');
set(lgd4, 'FontSize', 9, 'FontWeight', 'bold');

%% === Functions === 

% Sistem's differential equations:

function sigma_dot = mrp_dot(sigma, omega)
    sigma_dot = 0.25 * ((1 - sigma' * sigma) * eye(3) + 2 * skew(sigma) + 2 * (sigma * sigma')) * omega;
end

function [u] = control(t, dt, mrp, omega, mode, K, P, I_RW, L, u_max, Gs, hs, Ki, sigma_BR_init, omega_BR_init)
    global sigma_BR_prev
    global z
    sigma_RN = target_attitude(t, mode);
    sigma_BR = dcm_to_mrp(mrp_to_rotation_matrix(mrp) * mrp_to_rotation_matrix(sigma_RN)');
    omega_RN = target_rate(t, mode);
    omega_RN_dot = target_rate_rate(t, dt, mode);
    DCM_BR = mrp_to_rotation_matrix(sigma_BR);
    omega_RN_body_frame = DCM_BR * omega_RN;
    omega_RN_dot_body_frame = DCM_BR * omega_RN_dot;
    omega_BR = omega - omega_RN_body_frame;
    
    if t < 0.02
        sigma_BR_prev = sigma_BR_init;
    end
    
    % Calculating the integral error by implementing an Euler integration
    % method onto the relative positioning, the integration is done at once
    % with all the other variables.
    %                       |
    %                       V
    
   % Initialize sigma_BR_integral and sigma_BR_prev

    persistent sigma_BR_integral;
    if isempty(sigma_BR_integral)
        sigma_BR_integral = zeros(3,1);             % Initialize only on the first call
        sigma_BR_prev = sigma_BR;                   % Initialize previous error
    end

    % Trapezoidal Integration Update
    z = K * sigma_BR_integral + I_RW * (omega_BR - omega_BR_init);
    sigma_BR_integral = sigma_BR_integral + (dt / 2) * (sigma_BR + sigma_BR_prev);

    % Update sigma_BR_prev for the next step
    sigma_BR_prev = sigma_BR;

    % Control law:
    % -K*mrp_BR - P * omega_BR + I * (omega_RN_dot - omega_BN X omega_RN) +
    % omega_BN X I * omega_BN
    % In order for the operation to work, the terms outside of the body
    % frame should be transformed. Namely: omega_RN and its derivative.
     
    u = K * sigma_BR + P * omega_BR - I_RW*((omega_RN_dot_body_frame - cross(omega,omega_RN_body_frame))) - cross(omega,(I_RW * omega)) - cross(omega,(Gs*hs)) + L + P*Ki*z;
    

%         u = u_max.*sign(u);
%         u = atan(u/u_max*pi/2)*2/pi*u_max; atan version
         
          for i = 1:length(u)
              if abs(u(i)) >= u_max
                 %u(i) = u_max * sign(u(i));
                 u = atan(u/u_max*pi/2)*2/pi*u_max;
             end
         end
end
% Dynamic differential equation

function [u,omega_dot] = omegaDot(t, dt, sigma, omega, mode, K, P, I_RW, Iws, L, deltaL, u_max, Gs, Omega_s, noise, Ki, sigma_BR_init, omega_BR_init)
    % wheel torque
    hs = Iws * (omega + Omega_s);
    
    u = control(t, dt, sigma, omega, mode, K, P, I_RW, L, u_max, Gs, hs, Ki, sigma_BR_init, omega_BR_init);

    % The dynamical model is:
    % I * omega_dot = - omega x I * omega + L
    

    omega_dot = I_RW\(-cross(omega, I_RW * omega)-cross(omega,(Gs * hs)) - Gs*u + L + deltaL + noise);
     

end
function Omega_s_dot = OmegaSDot(Iws, u, Gs, omega_dot)

    for i = 1:3
        Omega_s_dot = (u(i) - Iws * Gs(:,i)' * omega_dot(i))/Iws;
    end 
    
end

%% === Tools and Utilities ===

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