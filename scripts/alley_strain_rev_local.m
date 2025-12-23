
%% Code for caclulating logarithmic strain rates from node displacement grid
%{ 
Code accompanying manuscript "Continent-wide estimates of Antarctic strain 
rates from Landsat 8-derived velocity grids" by K.E. Alley, T.A. Scambos,
R.S. Anderson, H. Rajaram, A. Pope, and T. Haran, Journal of Glaciology,
2018

Note: This code depends on the function "locInterp2.m"

Instructions:
Input files: Provide paths to two velocity geotiffs (for the x- and y-
    direction velocities)
    Optionally: Provide a path to a grid of ice thicknesses. Velocities and
    ice thickness data must be the same size and pixels must align

Define no data values: Optionally, give a value for no data in the velocity
    and ice thickness grids (if using). You can also leave the default of
    NaN

Set parameters
    pixel_size: input pixel size in measurement units for velocity (and
        thickness) grids
    tol: set the tolerance for the adaptive time-stepping scheme (see
        supplemental information to paper). Default of 10^-4 should be adequate
        for most applications
    ydir: Set to 1 if the positive y-direction is in the upwards direction
        on the screen, and -1 if the positive y-direction is downwards
    thick_multiplier: If  using an ice thickness grid, use this to set
        the relative length scale for the calculation. Length scale is
        thick_multiplier*ice_thickness divided by the pixel size and rounded to
        the nearest integer number of pixels. Important: This is a half-length
        scale. If you would like to use a length scale of 8x the ice thickness,
        set this parameter to 4.
    length_scale: If not using an ice thickness grid, use this to set the
        half-length-scale to the desired value in distance units. Length
        scale will be rounded to the nearest integer number of pixels.
    maxR: If using a set length scale, set this to length_scale/pixel_size.
        If using a thickness-dependent length scale, set this to
        approximately the highest thickness/pixel_size you expect to use in
        the calculation. Lower values will speed up the calculation, but
        you will lose some accuracy at very large length scales.

 Define output file names: Provide paths where the script will save files 
    files for longitudinal, transverse, and shear strain rate geotiffs

No user input is required beyond line 97

%}

%% Define input files and set user-defined parameters

% Read in velocity geotiffs
%  [vx, vx_info] = geotiffread('filled_raster_node_data_vx.tif'); % x-component of velocity
%   [vy, vy_info] = geotiffread('filled_raster_node_data_vy.tif'); % y-component of velocity
%  tiffinfo=geotiffinfo('filled_raster_node_data_vx.tif'); % info from either geotiff

%%%%%% need to update this raster fill method for the v2.1 data.
  [vx, vx_info] = geotiffread('filled_raster_node_data_vx_itslivecorr.tif'); % x-component of velocity
  [vy, vy_info] = geotiffread('filled_raster_node_data_vy_itslivecorr.tif'); % y-component of velocity
  tiffinfo=geotiffinfo('filled_raster_node_data_vx_itslivecorr.tif'); % info from either geotiff
%  
 % Read in ice thickness geotiff, if using
 % If not using ice thickness, comment out next two lines
 [thick, thick_info] = geotiffread('../bed_data/amundsen_bedmachine_utm.tif');
 thickinfo=geotiffinfo('../bed_data/amundsen_bedmachine_utm.tif');

% Define values that represent no data; if there are no relevant values,
% leave default of NaN
vxNoData =  -9999; %NaN; %% -32767
vyNoData = -9999; % NaN; %% -32767
thickNoData = NaN; %%

% Set grid parameters
pixel_size = 250; %%750; % Pixel size in distance units 
tol = 10^-4; % Tolerance for error in adaptive time-stepping scheme; value
% is the percent difference between the two stake position estimates
% divided by 100

ydir = 1; % Set to 1 if positive y-velocities go up; -1 if down
thick_grid = 1; %1; % Set to 1 if using an ice thickness grid, 0 if not
thick_multiplier = 1; % If using an ice thickness grid, the length scale is
% defined as thick_multiplier*ice_thickness, rounded to the  nearest pixel
% size multiple (this is effectively a half-length scale)
length_scale = 250; %750  % If not using an ice thickness grid, define a single 
% length scale to be used throughout. This is in distance units !!!!!! this
% should corrospond to the longitudinal coupling length, for ice sheets,
% which is on the order of 4-10 ice thicknesses, according to Cuffey
maxR = 1; %4; % Set a maximum value for r, which is length_scale/pixel_size
% If using a single length scale, set it as length_scale/pixel size;
% If using a thickness grid, choose a reasonable estimate. Smaller maximum 
% values speed up the script but cut off the length scale in areas with 
% very thick ice. A maximum value is necessary for determining where the
% for-loop should start in the grid

time_max = 0.1*maxR*pixel_size/0.01;

%% Define output filenames
% Give a path name for the output files for each grid. Should end in .tif
elonOut = 't2_elon_r250k.tif';
eshearOut = 't2_eshear_r250k.tif';
etransOut = 't2_etrans_r250k.tif';
exx_out = 't2_exx_r250k.tif';
exy_out = 't2_exy_r250k.tif';
eyy_out = 't2_eyy_r250k.tif';

fname_maxExt = 't2_MaxExtension_r250k.tif';
fname_minExt = 't2_MinExtension_r250k.tif';
fnameMaxTheta = 't2_MaxExtension_radian_r250k.tif';
fnameMinTheta = 't2_MinExtension_radian_r250k.tif';
fnameMaxThetaAzimuth = 't2_MaxExtensionAzimuth_radian_r250k.tif';
fnameMinThetaAzimuth = 't2_MinExtensionAzimuth_radian_r250k.tif';

%% Finish setting parameters
% No user input required beyond this line.

r = round(length_scale/pixel_size); % Finds the nearest number of pixels to the given length scale;
if r == 0 % If the length scale rounds to 0, set it to 1
    r = 1;
end
r = cast(r,'double');

% The actual length scale used will be r*pixel_size

% Remove erroneous thickness values
 thick(thick<0)=0;
 
% Set no data values to NaN
vx(vx==vxNoData)=NaN;
vy(vy==vyNoData)=NaN;
thick(thick==thickNoData)=NaN;

% Local square dimensions 
locMult = 2; 
% This sets the dimensions of the local square extracted at each time step;
% the default dimensions are 2*locMult*length_scale

%% Initialize calculations

% Create arrays that the calculated values will be written into
centerAlphas = zeros(size(vx));
curXVels = zeros(1,5);
curYVels = zeros(1,5);
checkXVels = zeros(1,5);
checkYVels = zeros(1,5);
checkRowCoords = zeros(1,5);
checkColCoords = zeros(1,5);
errorCriteriaX = zeros(1,5);
errorCriteriaY = zeros(1,5);
newRowCoords = zeros(1,5);
newColCoords = zeros(1,5);
exGrid = zeros(size(vx)) + NaN;
exyGrid = zeros(size(vx)) + NaN;
eyGrid = zeros(size(vx)) + NaN;
rGrid = zeros(size(vx)) + NaN;

dHdx = zeros(size(vx)) + NaN;
dHdy = zeros(size(vx)) + NaN;
%%% initialize a new grid for principal strains – note that exypGrid should be equal to zero everywhere there is data.
expGrid = zeros(size(vx))+NaN;
exypGrid = zeros(size(vx))+NaN;
eypGrid=zeros(size(vx))+NaN;
MaxExt= zeros(size(vx))+NaN;
MinExt=zeros(size(vx))+NaN;
centerPrincipalTheta=zeros(size(vx))+NaN;
centerMaxTheta=zeros(size(vx))+NaN;
centerMinTheta=zeros(size(vx))+NaN;
centerMaxThetaAzimuth=zeros(size(vx))+NaN;
centerMinThetaAzimuth=zeros(size(vx))+NaN;
e1=zeros(size(vx))+NaN;
e1_U=zeros(size(vx))+NaN;
e1_V=zeros(size(vx))+NaN;
e1_angle=zeros(size(vx))+NaN;
e2 = zeros(size(vx))+NaN;
e2_U=zeros(size(vx))+NaN;
e2_V=zeros(size(vx))+NaN;
e2_angle=zeros(size(vx))+NaN;


[rows,cols] = size(vx);

% Define the lengths of the segments at the beginning of each calculation
l0a1 = r;
l0a2 = r;
l0b1 = r*sqrt(2);
l0b2 = r*sqrt(2);
l0c1 = r;
l0c2 = r;
l0d1 = r*sqrt(2);
l0d2 = r*sqrt(2);

% Local square dimensions
locDim = (2*locMult*r)+1;
locCent = ceil(locDim/2);

% Assign local coordinates to the stakes around each strain square
rowCoords = [locCent,locCent-r,locCent,locCent+r,locCent];
colCoords = [locCent,locCent,locCent+r,locCent,locCent-r];
% (In order, these are the center point, the top point, the right-hand
% point, the bottom point, and the left-hand point. In other words, it
% starts from the center and then moves clockwise from the top point.)


%% Loop through the velocity grids
for i=locMult*maxR+1:rows-locMult*maxR
    for j=locMult*maxR+1:cols-locMult*maxR
    %% Assign a local length scale if using an ice thickness grid
    if thick_grid==1
        h = thick(i,j);
        length_scale = thick_multiplier*h;
        r = round(length_scale/pixel_size); % Finds the nearest number of pixels to the given length scale;
        if isnan(h)==1
            continue
        end
        if r == 0 % If the length scale rounds to 0, set it to 1
            r = 1;
        elseif r > maxR
            r = maxR;
        end
        r = cast(r,'double');
        rGrid(i,j) = r;
        
        % Define the lengths of the segments at the beginning of each calculation
        l0a1 = r;
        l0a2 = r;
        l0b1 = r*sqrt(2);
        l0b2 = r*sqrt(2);
        l0c1 = r;
        l0c2 = r;
        l0d1 = r*sqrt(2);
        l0d2 = r*sqrt(2);

        % Local square dimensions
        locDim = (2*locMult*r)+1;
        locCent = ceil(locDim/2);

        % Assign local coordinates to the stakes around each strain square
        rowCoords = [locCent,locCent-r,locCent,locCent+r,locCent];
        colCoords = [locCent,locCent,locCent+r,locCent,locCent-r];
    end
    %% Initialize calculations for each center pixel
        % Set the initial strain experienced by each strain segment to zero
        stota1 = 0;
        stota2 = 0;
        stotb1 = 0;
        stotb2 = 0;
        stotc1 = 0;
        stotc2 = 0;
        stotd1 = 0;
        stotd2 = 0;
        
        % Set the current length of each strain segment to the original
        % lengths comprising the strain square
        lLasta1 = l0a1;
        lLasta2 = l0a2;
        lLastb1 = l0b1;
        lLastb2 = l0b2;
        lLastc1 = l0c1;
        lLastc2 = l0c2;
        lLastd1 = l0d1;
        lLastd2 = l0d2;
        
        % Set the current rows and columns to the coordinates of the strain
        % square
        curRows = rowCoords;
        curCols = colCoords;
        
        % Extract an array around the center point (i,j) that represents
        % twice the dimensions of the strain square in order to make later
        % calculations. This is the "local grid"
        sqVx = vx((i-(locMult*r)):(i+(locMult*r)),(j-(locMult*r)):(j+(locMult*r)));
        sqVy = vy((i-(locMult*r)):(i+(locMult*r)),(j-(locMult*r)):(j+(locMult*r)));
        sqThick = thick((i-(locMult*r)):(i+(locMult*r)),(j-(locMult*r)):(j+(locMult*r)));
      
        % Extract an array around the center point (i,j) that represents
        % just the strain square in order to calculate the average velocity
        % at the center point and determine a reasonable time interval
        sqVxmean = vx((i-r):(i+r),(j-r):(j+r));
        sqVymean = vy((i-r):(i+r),(j-r):(j+r));
        [sqRows,sqCols] = size(sqVx);
        % Calculate mean velocity
        %meanX = nanmean(nanmean(sqVxmean));
        meanX = mean(mean(sqVxmean, "omitnan"),"omitnan");
        %meanY = nanmean(nanmean(sqVymean));
        meanY = mean(mean(sqVymean, "omitnan"),"omitnan");
        meanVel = sqrt(meanX^2+meanY^2);
        
        % Let the stakes move by approximately one tenth of the length scale
        time = 0.1*r*pixel_size/meanVel;
        time = min(time, time_max);

        dtOrig = pixel_size/meanVel*.05; % Initialize time step as the time it takes to move 
        % a twentieth of the pixel length, according to the average velocity
        dt = dtOrig;
        t = 0; % Initialize time tracker
        
        % Extract the x- and y-velocities at the original stake positions
        for k = 1:5
            curXVels(k) = sqVx(rowCoords(k),colCoords(k));
            curYVels(k) = sqVy(rowCoords(k),colCoords(k));
        end
        if any(isnan([curXVels,curYVels]))==1
            continue
            % Go to the next pixel in the for-loop if any of the current
            % velocities are NaNs
        end
        
        %% Let the stakes move and measure strain rates
            while t<time
                % Move the stakes according to the x- and y-velocities and the
                % time step. Calculate the new column and row positions.
                % Also calculate the column and row positions according to
                % the improved Euler method to check for accuracy.
                t = t+dt;
                for k = 1:5
                    newRowCoords(k) = curRows(k) - ydir*curYVels(k)*dt/pixel_size;
                    newColCoords(k) = curCols(k) + curXVels(k)*dt/pixel_size;
                    [checkXVels(k),checkYVels(k)] = locInterp2(curRows(k),curCols(k),sqVx,sqVy);
                    checkRowCoords(k) = curRows(k) - ydir*0.5*(curYVels(k)+checkYVels(k))*dt/pixel_size;
                    checkColCoords(k) = curCols(k) + 0.5*(curXVels(k)+checkXVels(k))*dt/pixel_size;
                    errorCriteriaY(k) = abs((checkRowCoords(k)-newRowCoords(k))/checkRowCoords(k));
                    errorCriteriaX(k) = abs((checkColCoords(k)-newColCoords(k))/checkColCoords(k));
                end
                if any(isnan([checkXVels,checkYVels]))==1
                    break
                end
                %% Adaptive time stepping
                if any([errorCriteriaY,errorCriteriaX] >= tol)==1
                    t = t-dt; % Reverse the time to what it was before
                    dt = dt/2; % Make a smaller time step
                    % We leave the current rows, columns, and velocities the
                    % same    
                else
                %% Make final calculations
                % Check to be sure that the stakes haven't moved outside of the
                % local grid
                    if max(newRowCoords) <= sqRows && max(newColCoords) <= sqCols && min(newRowCoords)>=1 && min(newColCoords)>=1
                        % Calculate the current length 
                        lfa1 = sqrt((newRowCoords(1) - newRowCoords(2))^2+(newColCoords(1)-newColCoords(2))^2);
                        lfa2 = sqrt((newRowCoords(1) - newRowCoords(4))^2+(newColCoords(1)-newColCoords(4))^2);
                        lfb1 = sqrt((newRowCoords(2) - newRowCoords(5))^2+(newColCoords(2)-newColCoords(5))^2);
                        lfb2 = sqrt((newRowCoords(3) - newRowCoords(4))^2+(newColCoords(3)-newColCoords(4))^2);
                        lfc1 = sqrt((newRowCoords(1) - newRowCoords(5))^2+(newColCoords(1)-newColCoords(5))^2);
                        lfc2 = sqrt((newRowCoords(1) - newRowCoords(3))^2+(newColCoords(1)-newColCoords(3))^2);
                        lfd1 = sqrt((newRowCoords(2) - newRowCoords(3))^2+(newColCoords(2)-newColCoords(3))^2);
                        lfd2 = sqrt((newRowCoords(4) - newRowCoords(5))^2+(newColCoords(4)-newColCoords(5))^2);

                        % Calculate the current strains and strain rates
                        stra1 = log(lfa1/lLasta1);
                        stra2 = log(lfa2/lLasta2);
                        strb1 = log(lfb1/lLastb1);
                        strb2 = log(lfb2/lLastb2);
                        strc1 = log(lfc1/lLastc1);
                        strc2 = log(lfc2/lLastc2);
                        strd1 = log(lfd1/lLastd1);
                        strd2 = log(lfd2/lLastd2);

                        ea1 = stra1/dt;
                        ea2 = stra2/dt;
                        eb1 = strb1/dt;
                        eb2 = strb2/dt;
                        ec1 = strc1/dt;
                        ec2 = strc2/dt;
                        ed1 = strd1/dt;
                        ed2 = strd2/dt;
                  
                        % Update the new rows and columns as current
                        curRows = newRowCoords;
                        curCols = newColCoords;
                        
                        % Update the current lengths as the previous
                        % lengths
                        lLasta1 = lfa1;
                        lLasta2 = lfa2;
                        lLastb1 = lfb1;
                        lLastb2 = lfb2;
                        lLastc1 = lfc1;
                        lLastc2 = lfc2;
                        lLastd1 = lfd1;
                        lLastd2 = lfd2;
                        
                        % Update the running total of strain for each
                        % segment
                        stota1 = stota1 + stra1;
                        stota2 = stota2 + stra2;
                        stotb1 = stotb1 + strb1;
                        stotb2 = stotb2 + strb2;
                        stotc1 = stotc1 + strc1;
                        stotc2 = stotc2 + strc2;
                        stotd1 = stotd1 + strd1;
                        stotd2 = stotd2 + strd2;
                        
                        % Calculate final strain rate components
                        ea1f = stota1/t;
                        ea2f = stota2/t;
                        eb1f = stotb1/t;
                        eb2f = stotb2/t;
                        ec1f = stotc1/t;
                        ec2f = stotc2/t;
                        ed1f = stotd1/t;
                        ed2f = stotd2/t;

                        % Reset the time step
                        dt = dtOrig;

                        % Set the current velocities to those calculated at
                        % the end of the time step
                        curXVels = checkXVels;
                        curYVels = checkYVels;

             
                    else
                        break
                    end
                    % If a stake has moved outside the strain square, leave the
                    % current rows and columns and current velocities the same
                    % as the previous time step, and simply move on to
                    % calculating the strain rate components. This will be the
                    % final value for this strain square. Change the time to
                    % kick it out of the while loop
                end
            end
            if t<.5*time % Don't calculate values if the stakes have been 
                % allowed to move for less than half of the designated time
                % increment
                exGrid(i,j) = nan;
                eyGrid(i,j) = nan;
                exyGrid(i,j) = nan;
                centerAlphas(i,j) = nan;
            else
            %% Create strain rate grids

            % Average the strain rate components
            ea = (ea1f + ea2f)/2;
            eb = (eb1f + eb2f)/2;
            ec = (ec1f + ec2f)/2;
            ed = (ed1f + ed2f)/2;
            
            % Calculate coordinate-oriented strain values
            exGrid(i,j) = .25*(eb + ed - ea) + .75*ec;
            exyGrid(i,j) = .5*eb - .5*ed;
            eyGrid(i,j) = .75*ea + .25*(eb + ed - ec);
    
            
            %% Calculate flow orientation
            % Calculate a grid of flow directions so that the grid-oriented
            % strain rates can be rotated outside of the for-loop to align with
            % local flow directions
            centerVelX = vx(i,j);
            centerVelY = vy(i,j);
            if centerVelX>0 && centerVelY>0
                centerAlphas(i,j) = atand(centerVelY/centerVelX);
            elseif centerVelX<0 && centerVelY>0
                centerAlphas(i,j) = atand(centerVelY/centerVelX)+180;
            elseif centerVelX<0 && centerVelY<0
                centerAlphas(i,j) = atand(centerVelY/centerVelX)+180;
            elseif centerVelX>0 && centerVelY<0
                centerAlphas(i,j) = atand(centerVelY/centerVelX)+360;
            elseif centerVelX>0 && centerVelY==0
                centerAlphas(i,j) = 0;
            elseif centerVelX==0 && centerVelY>0
                centerAlphas(i,j) = 90;
            elseif centerVelX<0 && centerVelY==0
                centerAlphas(i,j) = 180;
            elseif centerVelX==0 && centerVelY<0
                centerAlphas(i,j) = 270;
            end
            end
    
    %%% hehlen edits for pricipal Axes, and directions

    %%% find the angle of rotation to make shear strain zero
        centerPrincipalTheta(i,j)=(1/2)*atan((2*exyGrid(i,j))/(exGrid(i,j)-eyGrid(i,j)));
       
        
        %% check that values are between 0, 2pi
        %{
        if centerPrincipalTheta(i,j)<0
	        centerPrincipalTheta(i,j)=centerPrincipalTheta(i,j)+2*pi;
        elseif centerPrincipalTheta(i,j)>2*pi
	        centerPrincipalTheta(i,j)=centerPrincipalTheta(i,j)-2*pi;
        end
        %}

        %% apply rotation
        expGrid(i,j) = exGrid(i,j)*cos(centerPrincipalTheta(i,j))^2+eyGrid(i,j)*sin(centerPrincipalTheta(i,j))^2 + exyGrid(i,j)*sin(2*centerPrincipalTheta(i,j));
        eypGrid(i,j) = exGrid(i,j)*sin(centerPrincipalTheta(i,j))^2+eyGrid(i,j)*cos(centerPrincipalTheta(i,j))^2 - exyGrid(i,j)*sin(2*centerPrincipalTheta(i,j));
        %% here because it should equal zero and if it doesn’t we have a problem
        exypGrid(i,j)= (1/2)*(eyGrid(i,j)-exGrid(i,j))*sin(2*centerPrincipalTheta(i,j))+exyGrid(i,j)*cos(2*centerPrincipalTheta(i,j));
        
        %% check to see which axis is the maximum principal strain, and record the angles and magnitudes
        %% this might have been easier if the process was in eigen vectors and values
        if expGrid(i,j) > eypGrid(i,j)
	        MaxExt(i,j)=expGrid(i,j);
	        centerMaxTheta(i,j)=centerPrincipalTheta(i,j);
	        MinExt(i,j)=eypGrid(i,j);
	        centerMinTheta(i,j)= centerPrincipalTheta(i,j)+pi/2;
            if centerMinTheta(i,j)>2*pi
                centerMinTheta(i,j) = centerMinTheta(i,j) - 2*pi;
            end
        else
	        MaxExt(i,j)=eypGrid(i,j);
	        centerMaxTheta(i,j) = centerPrincipalTheta(i,j)+pi/2;
            if centerMaxTheta(i,j)>2*pi
                centerMaxTheta(i,j) = centerMaxTheta(i,j) - 2*pi;
            end
	        MinExt(i,j)=expGrid(i,j);
	        centerMinTheta(i,j) = centerPrincipalTheta(i,j);
        end 
    
        %Add a transform to write theta also as angle from North.
        centerMaxThetaAzimuth(i,j)= 2*pi - centerMaxTheta(i,j) + pi/2;
        if centerMaxThetaAzimuth(i,j) > 2*pi
	        centerMaxThetaAzimuth(i,j)= centerMaxThetaAzimuth(i,j) -2*pi;
        end
        centerMinThetaAzimuth(i,j) = centerMaxThetaAzimuth(i,j) + pi/2;
        if centerMinThetaAzimuth(i,j) > 2*pi
	        centerMinThetaAzimuth(i,j) = centerMinThetaAzimuth(i,j) - 2*pi;
        end

        %%% let do it again, but by eigenvalues
        A=[exGrid(i,j),exyGrid(i,j);exyGrid(i,j),eyGrid(i,j)];

        %% sort the eigenvalues and vectors (so first will be max principal extension)
        [V,D]=eig(A,'vector');
%        [D, ind]=sort(D, 'descend');
%        V=V(:,ind);

        if D(1)>D(2)
            e1(i,j) = D(1);
            e1_U(i,j)=V(1,1);
            e1_V(i,j)=V(2,1);
            e2(i,j) = D(2);
            e2_U(i,j)=V(1,2);
            e2_V(i,j)=V(2,2);
        else
            e1(i,j) = D(2);
            e1_U(i,j)=V(1,2);
            e1_V(i,j)=V(2,2);
            e2(i,j) = D(1);
            e2_U(i,j)=V(1,1);
            e2_V(i,j)=V(2,1);
        end
        %% save eigen values with U, V (x, y) 

        %% calculate the angle for comparision later
        e1_angle(i,j)=acos(dot([0,1],[e1_U(i,j);e1_V(i,j)]));
        %% set it between 0,2pi
        if e1_U(i,j) >=0
            e1_angle(i,j)= e1_angle(i,j);
        else
            e1_angle(i,j)=2*pi - e1_angle(i,j);
        end
        % second eigen vector angle is orthogonal
        e2_angle(i,j)=e1_angle(i,j)+2*pi;
        % set it between 0,2pi
        if e2_angle(i,j)>2*pi
            e2_angle(i,j) = e2_angle(i,j) - 2*pi;
        end

    end %% end j iterations
end %% end i iterations

%% Rotate strains and finalize grids
elon = exGrid.*cosd(centerAlphas).^2 + 2*exyGrid.*sind(centerAlphas).*cosd(centerAlphas) + eyGrid.*sind(centerAlphas).^2;
etrans = exGrid.*sind(centerAlphas).^2 - 2*exyGrid.*sind(centerAlphas).*cosd(centerAlphas)+eyGrid.*cosd(centerAlphas).^2;
eshear = (eyGrid-exGrid).*sind(centerAlphas).*cosd(centerAlphas) + exyGrid.*(cosd(centerAlphas).^2-sind(centerAlphas).^2);

eEff = sqrt(abs(exGrid.*eyGrid-exyGrid.^2));
ez = -elon-etrans;

% Write out strain rate grids
geotiffwrite(elonOut, elon, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);
geotiffwrite(eshearOut, eshear, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);
geotiffwrite(etransOut, etrans, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);

%write out principal strain values
%geotiffwrite(exx_out, exGrid, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);
%geotiffwrite(exy_out, exyGrid, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);
%geotiffwrite(eyy_out, eyGrid, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);

%% Write out sorted principal strain values and axes directions
geotiffwrite(fname_maxExt, MaxExt, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);
geotiffwrite(fname_minExt, MinExt, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);
geotiffwrite(fnameMaxTheta, centerMaxTheta, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);
geotiffwrite(fnameMinTheta, centerMinTheta, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);
geotiffwrite(fnameMaxThetaAzimuth, centerMaxThetaAzimuth, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);
geotiffwrite(fnameMinThetaAzimuth, centerMinThetaAzimuth, vx_info, 'GeoKeyDirectoryTag',tiffinfo.GeoTIFFTags.GeoKeyDirectoryTag);


%%%%% lets save the appropriate cells in a table for convienent comparision
%%%%% with field data

path='../field_data/';
%%file='processed-no-rotation.csv';
%file='processed.csv';
file= 'processed_vel_corr.csv';
f=strcat(path,'\',file);
table=readtable(f);
x=[];
y=[];
xabs=[];
yabs=[];


%%% get a new set of x,y nearest for use
for i=1:length(table.centerx)
    xabs=[xabs,floor((table.centerx(i)+83237)/250)];
    yabs=[yabs,floor((1959130-table.centery(i))/250)];
    
end

%relative row col, in local amount
x=xabs-min(xabs)+1;
y=yabs-min(yabs)+1;

lstrainnodes=cell2table(cell(0,21), 'VariableNames', {'centerx', 'centery','vx','vy', 'exx', 'exy','eyy', 'elon', 'etrans','eshear','lambda1', 'e1U','e1V', 'e1_angle','lambda2','e2U','e2V','e2_angle', 'exxp','exyp','eyyp'});

for i =1:length(x)
    lstrainnodes.centerx(i)=xabs(i)*250-83237;
    lstrainnodes.centery(i)=1959130-yabs(i)*250;
    lstrainnodes.vx(i)=vx(y(i),x(i));
    lstrainnodes.vy(i)=vy(y(i),x(i));
    lstrainnodes.exx(i)=exGrid(y(i),x(i));
    lstrainnodes.exy(i)=exyGrid(y(i),x(i));
    lstrainnodes.eyy(i)=eyGrid(y(i),x(i));
    lstrainnodes.elon(i)=elon(y(i),x(i));
    lstrainnodes.eshear(i)=eshear(y(i),x(i));
    lstrainnodes.etrans(i)=etrans(y(i),x(i));
    lstrainnodes.lambda1(i)=e1(y(i),x(i));
    lstrainnodes.e1U(i)=e1_U(y(i),x(i));
    lstrainnodes.e1V(i)=e1_V(y(i),x(i));
    lstrainnodes.e1_angle(i)=e1_angle(y(i),x(i));
    lstrainnodes.lambda2(i)=e2(y(i),x(i));
    lstrainnodes.e2U(i)=e2_U(y(i),x(i));
    lstrainnodes.e2V(i)=e2_V(y(i),x(i));
    lstrainnodes.e2_angle(i)=e2_angle(y(i),x(i));
    lstrainnodes.exxp(i)=expGrid(y(i),x(i));
    lstrainnodes.exyp(i)=exypGrid(y(i),x(i));
    lstrainnodes.eyyp(i)=eypGrid(y(i),x(i));
end

%% save it:
writetable(lstrainnodes, '../strain_analysis/lstrain_on_nodes.csv');
