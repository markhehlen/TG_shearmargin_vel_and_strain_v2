%%% here we are going to have to caluclate instantaneous strain inside of
%%% matlab. and load into it the gridded data of ITS_LIVE
function cronin_matlab_update_batch()
	pwd

	%% load data
	itslive2024vx="../itslive/rotated_utm13s/vx_2024_utm.tiff";
	itslive2024vy="../itslive/rotated_utm13s/vy_2024_utm.tiff";

	%% get the gnss data
	%%file="C:\Cambridge\Antarctica_23-34\T2\processed_resurvey\resurvey_gpstime_joined_with_vel_and_errors.csv";
	file="../field_data/resurvey_gpstime_joined_with_vel_and_errors_itslivecorr.csv";
	%fileout= "cronin_ITSLIVE_MATLAB.csv";
	fileout= "../strain_analysis/cronin_ITSLIVE_MATLAB_itslivecorr.csv";
	gnssdata=readtable(file);
	gnssdata=sortrows(gnssdata, 1);

	%fileout= "cronin_nodes_MATLAB.csv";

	%% set code indices
	for j=1:length(gnssdata.Name)
		gnssdata.Code(j)=gnssdata.Code(j)+1;
	end

	%% develop the triangles in tri() for nodes

	tri=[];
	for i=1:height(gnssdata)
		if i<11
			tri=[tri;[i,i+1,(i*2)+11]];
		end
		if (i>11) && (i<74)
			if ((i==32) || (i==53) || (i==74))
			else
				tri=[tri;[i,i+1,i+22]];
			end
		end
		if ((i>32) && (i<95))
			if (i==53) || (i==74) || (i==95)
			else
				tri=[tri;[i,i+1,i-21]];
			end
		end
		if (i>95) && (i<106)
			tri=[tri;[i,i+1, 76+2*(i-96)]];
		end
	end

	% Read in velocity geotiffs
	  % [vx, vx_info] = geotiffread('C:\Cambridge\alley_strain\rotation\itslive_rot_amundsen_vx_utm.tif'); % x-component of velocity
	  [vx, vx_info] = geotiffread(itslive2024vx); % x-component of velocity
	  % [vy, vy_info] = geotiffread('C:\Cambridge\alley_strain\rotation\itslive_rot_amundsen_vy_utm.tif'); % y-component of velocity
	  [vy, vy_info] = geotiffread(itslive2024vy); % y-component of velocity
	   [vx_err_raster, vx_err_info] = geotiffread('../itslive/rotated_utm13s/vx_err_2024_utm.tiff');
	   [vy_err_raster, vy_err_info] = geotiffread('../itslive/rotated_utm13s/vy_err_2024_utm.tiff');
	  %tiffinfo=geotiffinfo('C:\Cambridge\alley_strain\rotation\itslive_rot_amundsen_vx_utm.tif'); % info from either geotiff
	 tiffinfo=geotiffinfo(itslive2024vx);

	% Define values that represent no data; if there are no relevant values,
	% leave default of NaN
	vxNoData =  -32767; %NaN; %% -32767
	vyNoData = -32767; % NaN; %% -32767

	  %% crop data to the T2 grid for now
	path=fileparts(mfilename('fullpath'));
	f=fullfile(path, '..','field_data','processed_itslive_corr.csv');
	%f = char(java.io.File(f).getCanonicalPath);
	data=readtable(f);
	%%% this doesn't work the way you want it to, as  it ends up slicing your
	%%% grid data into 151x151 elements rather than a clean 151x1 array
	x=[];
	y=[];
	%%% get a new set of node xs  and ys in x=column, y=row nearest for use
	for i=1:length(gnssdata.Easting)
		x=[x,floor((gnssdata.Easting(i)-vx_info.XWorldLimits(1))/vx_info.CellExtentInWorldX)];
		y=[y,floor((vx_info.YWorldLimits(2)-gnssdata.Northing(i))/vx_info.CellExtentInWorldY)];
	end

	% initialize the output table before the iterations
	%output=cell2table(cell(0,26), 'VariableNames', {'tri', 'centerx', 'centery', 'tx', 'ty', 'trans_mag', 'azimuth_t', 'azimuth_t_deg', 'omega', 'exx', 'exy', 'eyy', 'elon', 'etrans', 'eshear', 'lambda1', 'e1x', 'e1y', 'lambda2', 'e2x', 'e2y', 'azimuth_p', 'azimuth_p_deg', 'exxp', 'exyp', 'eyyp'});

	output=cell2table(cell(0,32), 'VariableNames', {'tri', 'centerx', 'centery', 'tx', 'vx_err','ty','vy_err', 'trans_mag', 'azimuth_t', 'azimuth_t_deg', 'omega','omega_err', 'exx', 'exx_err', 'exy','exy_err', 'eyy', 'eyy_err', 'elon', 'etrans', 'eshear', 'lambda1', 'e1x', 'e1y', 'lambda2', 'e2x', 'e2y', 'azimuth_p', 'azimuth_p_deg', 'exxp', 'exyp', 'eyyp'});

	%{
	function y= extract_row(node,y)

	if mod(node, length(y))>0
		y=mod(node,length(y));
	else
		y=15;
	end
	end

	function x = extract_column(node, y)

	if mod(node,length(y))==0
		x=floor(node/length(y));
	else
		x=floor(node/length(y))+1;
	end
	end
	%}

	function station=load_station(triangle, vx, vy, gnssdata, vx_err_raster, vy_err_raster, x, y)
							 %% list of 3   grids      table    grid        grid   
		%easting= [x(extract_column(triangle(1),y))*250-83237; x(extract_column(triangle(2),y))*250-83237; x(extract_column(triangle(3),y))*250-83237];
		%northing= [1959130-y(extract_row(triangle(1),y))*250; 1959130-y(extract_row(triangle(2),y))*250; 1959130-y(extract_row(triangle(3),y))*250];
		easting= [gnssdata.Easting(triangle(1)); ... 
			gnssdata.Easting(triangle(2)); ...
			gnssdata.Easting(triangle(3))];
		northing=[gnssdata.Northing(triangle(1)); ...
			gnssdata.Northing(triangle(2)); ...
			gnssdata.Northing(triangle(3))];
		dvx=[vx(y(triangle(1)),x(triangle(1))); vx(y(triangle(2)),x(triangle(2))); vx(y(triangle(3)),x(triangle(3)))];
		dvx_err=[vx_err_raster(y(triangle(1)),x(triangle(1))); vx_err_raster(y(triangle(2)),x(triangle(2))); vx_err_raster(y(triangle(3)),x(triangle(3)))];
		dvy=[vy(y(triangle(1)),x(triangle(1))); vy(y(triangle(2)),x(triangle(2))); vy(y(triangle(3)),x(triangle(3)))];
		dvy_err=[vy_err_raster(y(triangle(1)),x(triangle(1))); vy_err_raster(y(triangle(2)),x(triangle(2))); vy_err_raster(y(triangle(3)),x(triangle(3)))];
		station=table(easting, northing, dvx, dvy, dvx_err, dvy_err);

	end

	function [centerx, centery, centerx_utm13s, centery_utm13s, station] = define_center(station)

		centerx= (station.easting(1)+station.easting(2)+station.easting(3))/3;
		centery= (station.northing(1)+station.northing(2)+station.northing(3))/3;

		centerx_utm13s=centerx;
		centery_utm13s=centery;

		station.easting(1)=station.easting(1)-centerx;
		station.easting(2)=station.easting(2)-centerx;
		station.easting(3)=station.easting(3)-centerx;
		station.northing(1)=station.northing(1)-centery;
		station.northing(2)=station.northing(2)-centery;
		station.northing(3)=station.northing(3)-centery;

		centerx=centerx-centerx;
		centery=centery-centery;

	end

	function A= build_coeff_matrix(station)
		
		A= [ 1, 0, -station.northing(1), station.easting(1), station.northing(1), 0;
			 0, 1, station.easting(1), 0, station.easting(1), station.northing(1);
			 1, 0, -station.northing(2), station.easting(2), station.northing(2), 0;
			 0, 1, station.easting(2), 0, station.easting(2), station.northing(2);
			 1, 0, -station.northing(3), station.easting(3), station.northing(3), 0;
			 0, 1, station.easting(3), 0, station.easting(3), station.northing(3);
		];
	end

	function V=build_velocity_matrix(station)
		V=[ station.dvx(1);
			station.dvy(1);
			station.dvx(2);
			station.dvy(2);
			station.dvx(3);
			station.dvy(3);
			];
	end

	function [tx, ty, omega, exx,exy,eyy ] = solve_inverse(A,V)

		u= inv(A)*V;
		tx=u(1);
		ty=u(2);
		omega=u(3);
		exx=u(4);
		exy=u(5);
		eyy=u(6);

	end

	function [trans_vel_vec, trans_mag, trans_vel_unit_vec, azimuth_t, azimuth_t_deg, elon, etrans, eshear]= displacement_calc(tx,ty,exx, exy, eyy)

		trans_vel_vec=[tx,ty];
		trans_mag=sqrt(tx*tx+ty*ty);
		trans_vel_unit_vec=trans_vel_vec/trans_mag;
		azimuth1=acos(dot(trans_vel_unit_vec,[0;1]));

		if tx<0
			azimuth_t=2*pi- azimuth1;
			azimuth_t_deg= azimuth_t * 180/pi;
		else
			azimuth_t=azimuth1;
			azimuth_t_deg=azimuth_t*180/pi;
		end

		elon=exx*cos(azimuth_t)^2+eyy*sin(azimuth_t)^2+exy*sin(2*azimuth_t);
		etrans=exx*sign(azimuth_t)^2+eyy*cos(azimuth_t)^2-exy*sin(2*azimuth_t);
		eshear=(1/2)*(eyy-exx)*sin(2*azimuth_t)+exy*cos(2*azimuth_t);

	end

	function [exxp, exyp, eyyp, azimuth_p, azimuth_p_deg, lambda1, e1x, e1y, lambda2, e2x, e2y]=principal_calc(exx, exy, eyy)

	E =[ 
		 exx, exy;
		 exy, eyy
	   ];

	[F,L]= eig(E, 'vector');

			if L(1)>L(2)
				lambda1 = L(1);
				e1_U=F(1,1);
				e1_V=F(2,1);
				lambda2 = L(2);
				e2_U=F(1,2);
				e2_V=F(2,2);
			else
				lambda1 = L(2);
				e1_U=F(1,2);
				e1_V=F(2,2);
				lambda2 = L(1);
				e2_U=F(1,1);
				e2_V=F(2,1);
			end

			
			   %% unit eigenvectors --- theyre unit lengths standard  
			   % ---- fix this so that you aren't outputing exxp, exyp, eyyp as eigen vector values, thats for the rotated system.
			e1=[e1_U; e1_V];
			
			e2=[e2_U; e2_V];

			e1x=e1_U;
			e1y=e1_V;
			e2x=e2_U;
			e2y=e2_V;

			%% get azimuth angles for the eigen vectors
			az=acos(dot(e1,[0,1]));
			
			if e1_U<0
			azimuth_p=2*pi- az;
			azimuth_p_deg= azimuth_p * 180/pi;
			else
			azimuth_p=az;
			azimuth_p_deg=azimuth_p*180/pi;
			end

			%principal strain values

			%% to output exxp, exyp, eyyp, we need to find the angle of rotation to make shear strain zero
			theta_p=(1/2)*atan((2*exy)/(exx-eyy));
	%{
			if theta_p<0
				theta_p=theta_p+2*pi;
			elseif theta_p>2*pi
				theta_p=theta_p-2*pi;
			end
	%}
			%% apply rotation
			exxp = exx*cos(theta_p)^2+eyy*sin(theta_p)^2 + exy*sin(2*theta_p);
			eyyp = exx*sin(theta_p)^2+eyy*cos(theta_p)^2 - exy*sin(2*theta_p);
			%% here because it should equal zero and if it doesn’t we have a problem
			exyp= (1/2)*(eyy-exx)*sin(2*theta_p)+exy*cos(2*theta_p);
			if exyp ~= 0
				x=exxp;
				y=eyyp;
				xy=exyp;
				theta_p=(1/2)*atan((2*exyp)/(exxp-eyyp));
				exxp=x*cos(theta_p)^2+y*sin(theta_p)^2 + xy*sin(2*theta_p);
				eyyp =x*sin(theta_p)^2+y*cos(theta_p)^2 - xy*sin(2*theta_p);
				exyp= (1/2)*(y-x)*sin(2*theta_p)+xy*cos(2*theta_p);
			end
		  
	end

	function [tx_err, ty_err, omega_err, exx_err, exy_err, eyy_err] = calc_uncert(station, A)
		x1e=station.dvx_err(1);
		y1e=station.dvy_err(1);
		x2e=station.dvx_err(2);
		y2e=station.dvy_err(2);
		x3e=station.dvx_err(3);
		y3e=station.dvy_err(3);

		%% inv square of errors - sigmas
		S=[1/(x1e^2),0,0,0,0,0;
			0,1/(y1e^2),0,0,0,0;
			0,0,1/(x2e^2),0,0,0;
			0,0,0,1/(y2e^2),0,0;
			0,0,0,0,1/(x3e^2),0;
			0,0,0,0,0, 1/(y3e^2)];
		%solve Error matrix (the diagonal) with A^-1

		E= inv(transpose(A)*S*A);

		tx_err=E(1,1);
		ty_err=E(2,2);
		omega_err=E(3,3);
		exx_err=E(4,4);
		exy_err=E(5,5);
		eyy_err=E(6,6);


	end

	%% cycle over all tri{}
	for i=1:length(tri)
		if ~isempty(tri(i,:))
			station = load_station(tri(i,:), vx,vy, gnssdata, vx_err_raster, vy_err_raster, x, y);
			[centerx, centery, centerx_utm13s,centery_utm13s, station]=define_center(station);
			A=build_coeff_matrix(station);
			V=build_velocity_matrix(station);
			[tx,ty,omega,exx,exy,eyy]= solve_inverse(A,V);
			[trans_vel_vec, trans_mag, trans_vel_unit_vec, azimuth_t, azimuth_t_deg, elon, etrans, eshear]= displacement_calc(tx,ty,exx, exy, eyy);
			[exxp, exyp, eyyp, azimuth_p, azimuth_p_deg, lambda1, e1x, e1y, lambda2, e2x, e2y]=principal_calc(exx, exy, eyy);
			[vx_err, vy_err, omega_err, exx_err, exy_err, eyy_err] = calc_uncert(station, A);
			d_out=table([tri(i,:)], centerx_utm13s, centery_utm13s, tx, vx_err, ty, vy_err, trans_mag, azimuth_t, azimuth_t_deg, omega,omega_err, exx, exx_err, exy, exy_err, eyy, eyy_err, elon, etrans, eshear, lambda1, e1x, e1y, lambda2, e2x, e2y, azimuth_p, azimuth_p_deg, exxp, exyp, eyyp);
			d_out=renamevars(d_out, "Var1", "tri");
			d_out=renamevars(d_out, "centerx_utm13s", 'centerx');
			d_out=renamevars(d_out, "centery_utm13s", 'centery');
	% concat the output of the iteration to the final output table
			output=[output;d_out];
		end
	end

	%% end iterations
	%% write an output function
	writetable(output, fileout);



	%%% clip to the important data
	path='./field_data/';
	%%file='processed-no-rotation.csv';
	%file='processed.csv';
	file= 'processed_itslive_corr.csv';
	f=strcat(path,'\',file);
	table=readtable(f);

	istrain_itslive=cell2table(cell(0,28), 'VariableNames', {'centerx', 'centery','vx','vx_err','vy', 'vy_err', 'exx','exx_err', 'exy', 'exy_err', 'eyy', 'eyy_err', 'elon', 'omega', 'omega_err', 'etrans','eshear','lambda1', 'e1U','e1V', 'e1_angle','lambda2','e2U','e2V','e2_angle','exxp','exyp','eyyp'});


	for i=1:length(table.centerx)
		[valx, idx]=min(abs(table.centerx(i)-output.centerx)+abs(table.centery(i)-output.centery));
		%%fprintf('at %i, we match with error %d to output line: %i \n', i, valx, idx)

		istrain_itslive.centerx(i)=output.centerx(idx);
		istrain_itslive.centery(i)=output.centery(idx);
		istrain_itslive.vx(i)=output.tx(idx);
		istrain_itslive.vy(i)=output.ty(idx);
		istrain_itslive.exx(i)=output.exx(idx);
		istrain_itslive.exy(i)=output.exy(idx);
		istrain_itslive.eyy(i)=output.eyy(idx);
		istrain_itslive.elon(i)=output.elon(idx);
		istrain_itslive.omega(i)=output.omega(idx);
		istrain_itslive.eshear(i)=output.eshear(idx);
		istrain_itslive.etrans(i)=output.etrans(idx);
		istrain_itslive.lambda1(i)=output.lambda1(idx);
		istrain_itslive.e1U(i)=output.e1x(idx);
		istrain_itslive.e1V(i)=output.e1y(idx);
		istrain_itslive.e1_angle(i)=output.azimuth_p(idx);
		istrain_itslive.lambda2(i)=output.lambda2(idx);
		istrain_itslive.e2U(i)=output.e2x(idx);
		istrain_itslive.e2V(i)=output.e2y(idx);
		istrain_itslive.exxp(i)=output.exxp(idx);
		istrain_itslive.exyp(i)=output.exyp(idx);
		istrain_itslive.eyyp(i)=output.eyyp(idx);
		istrain_itslive.vx_err(i)=output.vx_err(i);
		istrain_itslive.vy_err(i)=output.vy_err(i);
		istrain_itslive.exx_err(i)=output.exx_err(i);
		istrain_itslive.exy_err(i)=output.exy_err(i);
		istrain_itslive.eyy_err(i)=output.eyy_err(i);
		istrain_itslive.omega_err(i)=output.omega_err(i);
	end

	%% save it:
	writetable(istrain_itslive, './strain_analysis/istrain_on_itslive.csv');
end