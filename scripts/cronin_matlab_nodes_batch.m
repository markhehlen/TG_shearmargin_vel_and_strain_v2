%% cronin_matlab_nodes_itslivecorr_batch.m
%% MATLAB -batch compatible version

%% load data
file = "../field_data/resurvey_gpstime_joined_with_vel_and_errors_itslivecorr.csv";
fileout = "../strain_analysis/cronin_nodes_MATLAB_itslivecorr.csv";
normalizedfileout = '../strain_analysis/istrain_on_nodes.csv';

% Use a safe variable name instead of 'table'
data_table = readtable(file);
data_table = sortrows(data_table, 1);

%% set code indices
for j = 1:height(data_table)
    data_table.Code(j) = data_table.Code(j) + 1;
end

%% initialize the output table before the iterations
output = cell2table(cell(0,32), 'VariableNames', {'tri', 'centerx', 'centery', 'tx', 'vx_err','ty','vy_err', 'trans_mag', 'azimuth_t', 'azimuth_t_deg', 'omega','omega_err', 'exx', 'exx_err', 'exy','exy_err', 'eyy', 'eyy_err', 'elon', 'etrans', 'eshear', 'lambda1', 'e1x', 'e1y', 'lambda2', 'e2x', 'e2y', 'azimuth_p', 'azimuth_p_deg', 'exxp', 'exyp', 'eyyp'});

%% develop triangles for nodes
tri = [];
for i = 1:height(data_table)
    if i < 11
        tri = [tri; [i, i+1, (i*2)+11]];
    end
    if (i > 11) && (i < 74)
        if ~ismember(i, [32, 53, 74])
            tri = [tri; [i, i+1, i+22]];
        end
    end
    if (i > 32) && (i < 95)
        if ~ismember(i, [53, 74, 95])
            tri = [tri; [i, i+1, i-21]];
        end
    end
    if (i > 95) && (i < 106)
        tri = [tri; [i, i+1, 76+2*(i-96)]];
    end
end

%% ===== Functions =====

function station = load_station(triangle, data_table)
    station = cell2table(cell(0,7), 'VariableNames', {'node', 'easting', 'dvx', 'dvx_err','northing', 'dvy', 'dvy_err'});
    for j = 1:3
        station(j,:) = {triangle(j), ...
                        data_table.Easting(triangle(j)), ...
                        data_table.vx(triangle(j)), ...
                        0.091 + data_table.HRMS(triangle(j)) + data_table.final_HRMS(triangle(j)), ...
                        data_table.Northing(triangle(j)), ...
                        data_table.vy(triangle(j)), ...
                        0.091 + data_table.HRMS(triangle(j)) + data_table.final_HRMS(triangle(j))};
    end
end

function [centerx, centery, centerx_utm13s, centery_utm13s, station] = define_center(station)
    centerx = mean(station.easting);
    centery = mean(station.northing);
    centerx_utm13s = centerx;
    centery_utm13s = centery;
    
    station.easting = station.easting - centerx;
    station.northing = station.northing - centery;
    
    centerx = 0;
    centery = 0;
end

function A = build_coeff_matrix(station)
    A = [1,0,-station.northing(1),station.easting(1),station.northing(1),0;
         0,1,station.easting(1),0,station.easting(1),station.northing(1);
         1,0,-station.northing(2),station.easting(2),station.northing(2),0;
         0,1,station.easting(2),0,station.easting(2),station.northing(2);
         1,0,-station.northing(3),station.easting(3),station.northing(3),0;
         0,1,station.easting(3),0,station.easting(3),station.northing(3)];
end

function V = build_velocity_matrix(station)
    V = [station.dvx(1); station.dvy(1); station.dvx(2); station.dvy(2); station.dvx(3); station.dvy(3)];
end

function [tx, ty, omega, exx, exy, eyy] = solve_inverse(A,V)
    u = inv(A)*V;
    tx = u(1); ty = u(2); omega = u(3);
    exx = u(4); exy = u(5); eyy = u(6);
end

function [trans_vel_vec, trans_mag, trans_vel_unit_vec, azimuth_t, azimuth_t_deg, elon, etrans, eshear] = displacement_calc(tx,ty,exx,exy,eyy)
    trans_vel_vec = [tx, ty];
    trans_mag = norm(trans_vel_vec);
    trans_vel_unit_vec = trans_vel_vec / trans_mag;
    azimuth1 = acos(dot(trans_vel_unit_vec, [0 1]));
    if tx < 0
        azimuth_t = 2*pi - azimuth1;
    else
        azimuth_t = azimuth1;
    end
    azimuth_t_deg = azimuth_t * 180/pi;
    elon = exx*cos(azimuth_t)^2 + eyy*sin(azimuth_t)^2 + exy*sin(2*azimuth_t);
    etrans = exx*sign(azimuth_t)^2 + eyy*cos(azimuth_t)^2 - exy*sin(2*azimuth_t);
    eshear = 0.5*(eyy-exx)*sin(2*azimuth_t) + exy*cos(2*azimuth_t);
end

function [exxp, exyp, eyyp, azimuth_p, azimuth_p_deg, lambda1, e1x, e1y, lambda2, e2x, e2y] = principal_calc(exx, exy, eyy)
    E = [exx, exy; exy, eyy];
    [F,L] = eig(E, 'vector');
    if L(1) > L(2)
        lambda1 = L(1); e1x = F(1,1); e1y = F(2,1);
        lambda2 = L(2); e2x = F(1,2); e2y = F(2,2);
    else
        lambda1 = L(2); e1x = F(1,2); e1y = F(2,2);
        lambda2 = L(1); e2x = F(1,1); e2y = F(2,1);
    end
    e1 = [e1x; e1y];
    az = acos(dot(e1,[0;1]));
    if e1x < 0
        azimuth_p = 2*pi - az;
    else
        azimuth_p = az;
    end
    azimuth_p_deg = azimuth_p*180/pi;
    theta_p = 0.5 * atan2(2*exy, exx-eyy);
    exxp = exx*cos(theta_p)^2 + eyy*sin(theta_p)^2 + exy*sin(2*theta_p);
    eyyp = exx*sin(theta_p)^2 + eyy*cos(theta_p)^2 - exy*sin(2*theta_p);
    exyp = 0.5*(eyy-exx)*sin(2*theta_p) + exy*cos(2*theta_p);
    if exyp ~= 0
        x = exxp; y = eyyp; xy = exyp;
        theta_p = 0.5*atan2(2*exyp, exxp-eyyp);
        exxp = x*cos(theta_p)^2 + y*sin(theta_p)^2 + xy*sin(2*theta_p);
        eyyp = x*sin(theta_p)^2 + y*cos(theta_p)^2 - xy*sin(2*theta_p);
        exyp = 0.5*(y-x)*sin(2*theta_p) + xy*cos(2*theta_p);
    end
end

function [tx_err, ty_err, omega_err, exx_err, exy_err, eyy_err] = calc_uncert(station, A)
    x1e = station.dvx_err(1); y1e = station.dvy_err(1);
    x2e = station.dvx_err(2); y2e = station.dvy_err(2);
    x3e = station.dvx_err(3); y3e = station.dvy_err(3);
    S = diag([1/x1e^2, 1/y1e^2, 1/x2e^2, 1/y2e^2, 1/x3e^2, 1/y3e^2]);
    E = inv(A'*S*A);
    tx_err = E(1,1); ty_err = E(2,2); omega_err = E(3,3);
    exx_err = E(4,4); exy_err = E(5,5); eyy_err = E(6,6);
end

%% ===== Main loop =====
for i = 1:length(tri)
    if ~isempty(tri(i,:))
        station = load_station(tri(i,:), data_table);
        [centerx, centery, centerx_utm13s, centery_utm13s, station] = define_center(station);
        A = build_coeff_matrix(station);
        V = build_velocity_matrix(station);
        [tx, ty, omega, exx, exy, eyy] = solve_inverse(A,V);
        [trans_vel_vec, trans_mag, trans_vel_unit_vec, azimuth_t, azimuth_t_deg, elon, etrans, eshear] = displacement_calc(tx,ty,exx,exy,eyy);
        [exxp, exyp, eyyp, azimuth_p, azimuth_p_deg, lambda1, e1x, e1y, lambda2, e2x, e2y] = principal_calc(exx, exy, eyy);
        [vx_err, vy_err, omega_err, exx_err, exy_err, eyy_err] = calc_uncert(station, A);
        d_out = table(tri(i,:), centerx_utm13s, centery_utm13s, tx, vx_err, ty, vy_err, trans_mag, azimuth_t, azimuth_t_deg, omega, omega_err, exx, exx_err, exy, exy_err, eyy, eyy_err, elon, etrans, eshear, lambda1, e1x, e1y, lambda2, e2x, e2y, azimuth_p, azimuth_p_deg, exxp, exyp, eyyp);
        d_out = renamevars(d_out,"Var1","tri");
        d_out = renamevars(d_out,"centerx_utm13s","centerx");
        d_out = renamevars(d_out,"centery_utm13s","centery");
        output = [output; d_out];
    end
end

%% save main output
writetable(output, fileout);

%% standardized variables for comparison
istrain_nodes = cell2table(cell(0,28), 'VariableNames', {'centerx', 'centery','vx', 'vx_err','vy','vy_err', 'exx', 'exx_err', 'exy','exy_err','eyy','eyy_err','omega','omega_err', 'elon', 'etrans','eshear','lambda1', 'e1U','e1V', 'e1_angle','lambda2','e2U','e2V','e2_angle', 'exxp','exyp','eyyp'});

for i = 1:height(output)
    istrain_nodes.centerx(i) = output.centerx(i);
    istrain_nodes.centery(i) = output.centery(i);
    istrain_nodes.vx(i) = output.tx(i);
    istrain_nodes.vy(i) = output.ty(i);
    istrain_nodes.exx(i) = output.exx(i);
    istrain_nodes.exy(i) = output.exy(i);
    istrain_nodes.eyy(i) = output.eyy(i);
    istrain_nodes.omega(i) = output.omega(i);
    istrain_nodes.elon(i) = output.elon(i);
    istrain_nodes.eshear(i) = output.eshear(i);
    istrain_nodes.etrans(i) = output.etrans(i);
    istrain_nodes.lambda1(i) = output.lambda1(i);
    istrain_nodes.e1U(i) = output.e1x(i);
    istrain_nodes.e1V(i) = output.e1y(i);
    istrain_nodes.e1_angle(i) = output.azimuth_p(i);
    istrain_nodes.lambda2(i) = output.lambda2(i);
    istrain_nodes.e2U(i) = output.e2x(i);
    istrain_nodes.e2V(i) = output.e2y(i);
    istrain_nodes.exxp(i) = output.exxp(i);
    istrain_nodes.exyp(i) = output.exyp(i);
    istrain_nodes.eyyp(i) = output.eyyp(i);
    istrain_nodes.vx_err(i) = output.vx_err(i);
    istrain_nodes.vy_err(i) = output.vy_err(i);
    istrain_nodes.exx_err(i) = output.exx_err(i);
    istrain_nodes.exy_err(i) = output.exy_err(i);
    istrain_nodes.eyy_err(i) = output.eyy_err(i);
    istrain_nodes.omega_err(i) = output.omega_err(i);
end

%% save standardized output
writetable(istrain_nodes, normalizedfileout);
