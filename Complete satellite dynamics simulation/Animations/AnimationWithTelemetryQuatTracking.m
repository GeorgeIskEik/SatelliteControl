fv = stlread('CubesatObserverSolid.stl');
load("SimData.mat", "mrp_history", "tvec", "error_norm", "omega_history", "target_history");

mrp_history = mrp_history';  

%% === Setup figure ===
fig = figure('Units','pixels','Position',[100, 100, 1920, 1080]);

%% === CubeSat animation ===
subplot(1, 2, 1);
ax1 = gca;
axis equal;
light;
lighting gouraud;
material dull;
view(3);
xlabel('X'); ylabel('Y'); zlabel('Z');
grid on;
hold on;
title('CubeSat Attitude');

% Patch model
h = patch('Faces', fv.ConnectivityList, ...
          'Vertices', fv.Points, ...
          'FaceColor', [0.8 0.8 1.0], ...
          'EdgeColor', 'none');

% MRP norm label
mrp_text = text( ...
    'String', '‖σ‖ = 0', ...
    'Position', [0 0 -150], ...  
    'FontSize', 12, ...
    'Color', 'k', ...
    'BackgroundColor', 'w', ...
    'EdgeColor', 'k', ...
    'Margin', 2);

% Body-fixed axes
axisLength = 120;
x_axis = [0 0 0; -axisLength 0 0];
y_axis = [0 0 0; 0 -axisLength 0];
z_axis = [0 0 0; 0 0 axisLength];

hx = line(x_axis(:,1), x_axis(:,2), x_axis(:,3), 'Color', 'r', 'LineWidth', 2);
hy = line(y_axis(:,1), y_axis(:,2), y_axis(:,3), 'Color', 'g', 'LineWidth', 2);
hz = line(z_axis(:,1), z_axis(:,2), z_axis(:,3), 'Color', 'b', 'LineWidth', 2);

margin = 100;
model_size = 100;
xlim([-model_size/2 - margin, model_size/2 + margin]);
ylim([-model_size/2 - margin, model_size/2 + margin]);
zlim([-model_size/2 - margin, model_size/2 + margin]);

%% === Telemetry plot ===
subplot(1, 2, 2);
ax2 = gca;
hold on;
grid on;
title('Telemetry Data');
xlabel('Time [s]');
ylabel('Value');
has_mrp = exist('mrp_history', 'var'); 
% Plot handles (preallocate)
mrpLine = plot(NaN, NaN, 'k', 'DisplayName', '‖σ‖', 'LineWidth', 2);

has_mrp = exist('mrp_history', 'var');
if has_mrp
    sig1Line = plot(NaN, NaN, 'b', 'DisplayName', 'σ₁', 'LineWidth', 2);
    sig2Line = plot(NaN, NaN, 'r', 'DisplayName', 'σ₂', 'LineWidth', 2);
    sig3Line = plot(NaN, NaN, 'g', 'DisplayName', 'σ₃', 'LineWidth', 2);
end

% Plot reference
plot(tvec, target_history(:,1), 'b--', 'DisplayName', 'σ₁ target', 'LineWidth', 2);

plot(tvec, target_history(:,2), 'r--', 'DisplayName', 'σ₂ target', 'LineWidth', 2);

plot(tvec, target_history(:,3), 'g--', 'DisplayName', 'σ₃ target', 'LineWidth', 2);
legend('show');
xlim([tvec(1), tvec(end)]);

%% === Video setup ===
drawnow; 
frame = getframe(fig);  
v = VideoWriter('G:\Georges Stuff\SpacecraftDynamics\ExplicitIntegrationSolutions\Animation\Output\cubesat_rotation_stabilization_telemetry_quat2.mp4', 'MPEG-4');
v.FrameRate = 60;
open(v);

% Data buffers
mrpnorm_vals = zeros(length(tvec),1);
if has_mrp
    sig1_vals = zeros(length(tvec),1);
    sig2_vals = zeros(length(tvec),1);
    sig3_vals = zeros(length(tvec),1);
end

%% === Main animation loop ===
for i = 1:length(tvec)
    sigma = mrp_history(:, i);
    e = error_norm(i);
    q = MRP2EP(sigma);

    % Rotate model
    rotatedVertices = quat_rotate(q, fv.Points);
    set(h, 'Vertices', rotatedVertices);

    % Rotate body axes
    x_rot = quat_rotate(q, x_axis);
    y_rot = quat_rotate(q, y_axis);
    z_rot = quat_rotate(q, z_axis);
    set(hx, 'XData', x_rot(:,1), 'YData', x_rot(:,2), 'ZData', x_rot(:,3));
    set(hy, 'XData', y_rot(:,1), 'YData', y_rot(:,2), 'ZData', y_rot(:,3));
    set(hz, 'XData', z_rot(:,1), 'YData', z_rot(:,2), 'ZData', z_rot(:,3));

    % Update MRP norm label
    set(mrp_text, 'String', sprintf('‖σ‖ = %.5f', e));
    % Update MRP Telemetry norm
    mrp_vals(i) = e;
    set(mrpLine, 'XData', tvec(1:i), 'YData', mrp_vals(1:i));

    if has_mrp
        sig1_vals(i) = mrp_history(1,i);
        sig2_vals(i) = mrp_history(2,i);
        sig3_vals(i) = mrp_history(3,i);

        set(sig1Line, 'XData', tvec(1:i), 'YData', sig1_vals(1:i));
        set(sig2Line, 'XData', tvec(1:i), 'YData', sig2_vals(1:i));
        set(sig3Line, 'XData', tvec(1:i), 'YData', sig3_vals(1:i));
    end

    drawnow;
    frame = getframe(fig);
    writeVideo(v, frame);
end

%% === Finalize ===
close(v);
disp('Video saved as cubesat_rotation_stabilization_telemetry_quat2.mp4');

%% === Quaternion Helpers ===
function v_rot = quat_rotate(q, v)
    q = q / norm(q);  % Normalize quaternion
    q_conj = [q(1); -q(2:4)];
    
    v_rot = zeros(size(v));
    for i = 1:size(v,1)
        p = [0; v(i,:)'];
        qpv = quat_mult(quat_mult(q, p), q_conj);
        v_rot(i,:) = qpv(2:4)';
    end
end

function out = quat_mult(q, r)
    q0 = q(1); qv = q(2:4);
    r0 = r(1); rv = r(2:4);
    out = [q0*r0 - dot(qv,rv);
           q0*rv + r0*qv + cross(qv, rv)];
end
