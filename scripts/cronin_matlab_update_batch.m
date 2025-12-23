%%% updated code by gpt for consistency with the -batch call 

function cronin_matlab_update_batch()
    %%----------------------------
    %% Display current working directory
    %%----------------------------
    disp(['Current working directory: ', pwd]);

    %%----------------------------
    %% Load ITS_LIVE velocity data
    %%----------------------------
    itslive2024vx = "../itslive/rotated_utm13s/vx_2024_utm.tiff";
    itslive2024vy = "../itslive/rotated_utm13s/vy_2024_utm.tiff";

    [vx, vx_info] = geotiffread(itslive2024vx);
    [vy, vy_info] = geotiffread(itslive2024vy);
    [vx_err_raster, ~] = geotiffread('../itslive/rotated_utm13s/vx_err_2024_utm.tiff');
    [vy_err_raster, ~] = geotiffread('../itslive/rotated_utm13s/vy_err_2024_utm.tiff');
    tiffinfo = geotiffinfo(itslive2024vx);

    vxNoData = -32767;
    vyNoData = -32767;

    %%----------------------------
    %% Load GNSS data
    %%----------------------------
    file_gnss = fullfile('..','field_data','resurvey_gpstime_joined_with_vel_and_errors_itslivecorr.csv');
    gnss_data = readtable(file_gnss);  % renamed from 'table' to 'gnss_data'
    gnss_data = sortrows(gnss_data, 1);

    %% Increment code indices
    for j = 1:height(gnss_data)
        gnss_data.Code(j) = gnss_data.Code(j) + 1;
    end

    %%----------------------------
    %% Build triangles
    %%----------------------------
    tri = [];
    for i = 1:height(gnss_data)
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
            tri = [tri; [i, i+1, 76 + 2*(i-96)]];
        end
    end

    %%----------------------------
    %% Load processed ITS_LIVE CSV
    %%----------------------------
    script_dir = fileparts(mfilename('fullpath'));
    if isempty(script_dir)
        script_dir = pwd;  % fallback for -batch
    end
    f_itslive = fullfile(script_dir,'..','field_data','processed_itslive_corr.csv');
    itslive_data = readtable(f_itslive);  % renamed from 'table'

    %%----------------------------
    %% Map GNSS nodes to raster indices
    %%----------------------------
    x = [];
    y = [];
    for i = 1:length(gnss_data.Easting)
        x = [x, floor((gnss_data.Easting(i)-vx_info.XWorldLimits(1))/vx_info.CellExtentInWorldX)];
        y = [y, floor((vx_info.YWorldLimits(2)-gnss_data.Northing(i))/vx_info.CellExtentInWorldY)];
    end

    %%----------------------------
    %% Initialize output table
    %%----------------------------
    output = cell2table(cell(0,32), 'VariableNames', {'tri', 'centerx', 'centery', 'tx', 'vx_err','ty','vy_err', 'trans_mag', 'azimuth_t', 'azimuth_t_deg', 'omega','omega_err', 'exx', 'exx_err', 'exy','exy_err', 'eyy', 'eyy_err', 'elon', 'etrans', 'eshear', 'lambda1', 'e1x', 'e1y', 'lambda2', 'e2x', 'e2y', 'azimuth_p', 'azimuth_p_deg', 'exxp', 'exyp', 'eyyp'});

    %%----------------------------
    %% Nested functions
    %%----------------------------
    function station = load_station(triangle, vx, vy, gnss_data, vx_err_raster, vy_err_raster, x, y)
        easting = [gnss_data.Easting(triangle(1)); gnss_data.Easting(triangle(2)); gnss_data.Easting(triangle(3))];
        northing = [gnss_data.Northing(triangle(1)); gnss_data.Northing(triangle(2)); gnss_data.Northing(triangle(3))];
        dvx = [vx(y(triangle(1)), x(triangle(1))); vx(y(triangle(2)), x(triangle(2))); vx(y(triangle(3)), x(triangle(3)))];
        dvx_err = [vx_err_raster(y(triangle(1)), x(triangle(1))); vx_err_raster(y(triangle(2)), x(triangle(2))); vx_err_raster(y(triangle(3)), x(triangle(3)))];
        dvy = [vy(y(triangle(1)), x(triangle(1))); vy(y(triangle(2)), x(triangle(2))); vy(y(triangle(3)), x(triangle(3)))];
        dvy_err = [vy_err_raster(y(triangle(1)), x(triangle(1))); vy_err_raster(y(triangle(2)), x(triangle(2))); vy_err_raster(y(triangle(3)), x(triangle(3)))];
        station = table(easting, northing, dvx, dvy, dvx_err, dvy_err);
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
        tx = u(1); ty = u(2); omega = u(3); exx = u(4); exy = u(5); eyy = u(6);
    end

    function [trans_vel_vec, trans_mag, trans_vel_unit_vec, azimuth_t, azimuth_t_deg, elon, etrans, eshear]= displacement_calc(tx,ty,exx, exy, eyy)
        trans_vel_vec = [tx, ty];
        trans_mag = sqrt(tx^2 + ty^2);
        trans_vel_unit_vec = trans_vel_vec / trans_mag;
        azimuth1 = acos(dot(trans_vel_unit_vec, [0,1]));
        if tx < 0
            azimuth_t = 2*pi - azimuth1;
        else
            azimuth_t = azimuth1;
        end
        azimuth_t_deg = azimuth_t*180/pi;
        elon = exx*cos(azimuth_t)^2 + eyy*sin(azimuth_t)^2 + exy*sin(2*azimuth_t);
        etrans = exx*sign(azimuth_t)^2 + eyy*cos(azimuth_t)^2 - exy*sin(2*azimuth_t);
        eshear = (1/2)*(eyy-exx)*sin(2*azimuth_t) + exy*cos(2*azimuth_t);
    end

    function [exxp, exyp, eyyp, azimuth_p, azimuth_p_deg, lambda1, e1x, e1y, lambda2, e2x, e2y] = principal_calc(exx, exy, eyy)
        E = [exx, exy; exy, eyy];
        [F,L] = eig(E,'vector');
        if L(1)>L(2)
            lambda1 = L(1); e1x = F(1,1); e1y = F(2,1);
            lambda2 = L(2); e2x = F(1,2); e2y = F(2,2);
        else
            lambda1 = L(2); e1x = F(1,2); e1y = F(2,2);
            lambda2 = L(1); e2x = F(1,1); e2y = F(2,1);
        end
        e1 = [e1x; e1y]; e2 = [e2x; e2y];
        az = acos(dot(e1,[0,1]));
        if e1x<0
            azimuth_p = 2*pi - az;
        else
            azimuth_p = az;
        end
        azimuth_p_deg = azimuth_p*180/pi;
        theta_p = (1/2)*atan((2*exy)/(exx-eyy));
        exxp = exx*cos(theta_p)^2 + eyy*sin(theta_p)^2 + exy*sin(2*theta_p);
        eyyp = exx*sin(theta_p)^2 + eyy*cos(theta_p)^2 - exy*sin(2*theta_p);
        exyp = (1/2)*(eyy-exx)*sin(2*theta_p) + exy*cos(2*theta_p);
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

    %%----------------------------
    %% Loop over triangles
    %%----------------------------
    for i = 1:length(tri)
        if ~isempty(tri(i,:))
            station = load_station(tri(i,:), vx, vy, gnss_data, vx_err_raster, vy_err_raster, x, y);
            [centerx, centery, centerx_utm13s, centery_utm13s, station] = define_center(station);
            A = build_coeff_matrix(station);
            V = build_velocity_matrix(station);
            [tx, ty, omega, exx, exy, eyy] = solve_inverse(A,V);
            [trans_vel_vec, trans_mag, trans_vel_unit_vec, azimuth_t, azimuth_t_deg, elon, etrans, eshear] = displacement_calc(tx, ty, exx, exy, eyy);
            [exxp, exyp, eyyp, azimuth_p, azimuth_p_deg, lambda1, e1x, e1y, lambda2, e2x, e2y] = principal_calc(exx, exy, eyy);
            [vx_err, vy_err, omega_err, exx_err, exy_err, eyy_err] = calc_uncert(station, A);

            d_out = table({tri(i,:)}, centerx_utm13s, centery_utm13s, tx, vx_err, ty, vy_err, trans_mag, azimuth_t, azimuth_t_deg, omega, omega_err, exx, exx_err, exy, exy_err, eyy, eyy_err, elon, etrans, eshear, lambda1, e1x, e1y, lambda2, e2x, e2y, azimuth_p, azimuth_p_deg, exxp, exyp, eyyp);
            d_out = renamevars(d_out, "Var1", "tri");
            d_out = renamevars(d_out, "centerx_utm13s", "centerx");
            d_out = renamevars(d_out, "centery_utm13s", "centery");
            output = [output; d_out];
        end
    end

    %%----------------------------
    %% Write output CSV
    %%----------------------------
    fileout = fullfile('..','strain_analysis','cronin_ITSLIVE_MATLAB_itslivecorr.csv');
    writetable(output, fileout);
	itslive_file = fullfile(script_dir,'..','field_data','processed_itslive_corr.csv');
	itslive_table = readtable(itslive_file);  % renamed from 'table'

	istrain_itslive = cell2table(cell(0,28), 'VariableNames', {'centerx', 'centery','vx','vx_err','vy', 'vy_err', 'exx','exx_err', 'exy', 'exy_err', 'eyy', 'eyy_err', 'elon', 'omega', 'omega_err', 'etrans','eshear','lambda1','e1U','e1V','e1_angle','lambda2','e2U','e2V','e2_angle','exxp','exyp','eyyp'});

	for i = 1:height(itslive_table)
		[~, idx] = min(abs(itslive_table.centerx(i)-output.centerx) + abs(itslive_table.centery(i)-output.centery));

		istrain_itslive.centerx(i) = output.centerx(idx);
		istrain_itslive.centery(i) = output.centery(idx);
		istrain_itslive.vx(i) = output.tx(idx);
		istrain_itslive.vy(i) = output.ty(idx);
		istrain_itslive.exx(i) = output.exx(idx);
		istrain_itslive.exy(i) = output.exy(idx);
		istrain_itslive.eyy(i) = output.eyy(idx);
		istrain_itslive.elon(i) = output.elon(idx);
		istrain_itslive.omega(i) = output.omega(idx);
		istrain_itslive.eshear(i) = output.eshear(idx);
		istrain_itslive.etrans(i) = output.etrans(idx);
		istrain_itslive.lambda1(i) = output.lambda1(idx);
		istrain_itslive.e1U(i) = output.e1x(idx);
		istrain_itslive.e1V(i) = output.e1y(idx);
		istrain_itslive.e1_angle(i) = output.azimuth_p(idx);
		istrain_itslive.lambda2(i) = output.lambda2(idx);
		istrain_itslive.e2U(i) = output.e2x(idx);
		istrain_itslive.e2V(i) = output.e2y(idx);
		istrain_itslive.exxp(i) = output.exxp(idx);
		istrain_itslive.exyp(i) = output.exyp(idx);
		istrain_itslive.eyyp(i) = output.eyyp(idx);
		istrain_itslive.vx_err(i) = output.vx_err(idx);
		istrain_itslive.vy_err(i) = output.vy_err(idx);
		istrain_itslive.exx_err(i) = output.exx_err(idx);
		istrain_itslive.exy_err(i) = output.exy_err(idx);
		istrain_itslive.eyy_err(i) = output.eyy_err(idx);
		istrain_itslive.omega_err(i) = output.omega_err(idx);
	end

%%----------------------------
%% Save final strain table
%%----------------------------
output_file = fullfile(script_dir,'..','strain_analysis','istrain_on_itslive.csv');
writetable(istrain_itslive, output_file);
end