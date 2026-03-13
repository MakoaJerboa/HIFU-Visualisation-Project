% Clear variables to prepare simulation
clearvars;

% create empty array
karray = kWaveArray;

% define arc properties
radius    = 50e-3;              % [m]
diameter  = 30e-3;              % [m]
focus_pos = [-20e-3, 0];        % [m]

% add arc shaped element
elem_pos  = [10e-3, -40e-3];    % [m]
karray.addArcElement(elem_pos, radius, diameter, focus_pos);

% add arc shaped element
elem_pos  = [20e-3, 0];         % [m]
karray.addArcElement(elem_pos, radius, diameter, focus_pos);

% add arc shaped element
elem_pos  = [10e-3, 40e-3];     % [m]
karray.addArcElement(elem_pos, radius, diameter, focus_pos);

% move the array down 10 mm, and rotate by 10 degrees (this moves all the
% elements together)
karray.setArrayPosition([10e-3, 0], 10);

% sets grid properties
Nx = 256;
dx = 0.5e-3;
Ny = 256;
dy = 0.5e-3;
kgrid = kWaveGrid(Nx, dx, Ny, dy);

% medium properties of water
medium.sound_speed = 1500;

% creates time array
kgrid.makeTime(medium.sound_speed);

% assign binary mask from karray to the source mask
source.p_mask = karray.getArrayBinaryMask(kgrid);

% set source signals, one for each physical array element
f1 = 100e3; % 100 MHz frequency for first element
f2 = 200e3; % 200 Mhz frequency for second element
f3 = 500e3; % 500 Mhz frequency for third element
sig1 = toneBurst(1/kgrid.dt, f1, 3);
sig2 = toneBurst(1/kgrid.dt, f2, 5);
sig3 = toneBurst(1/kgrid.dt, f3, 5);

% combine source signals into one array
source_signal = zeros(2, max(length(sig1), length(sig2)));
source_signal(1, 1:length(sig1)) = sig1;
source_signal(2, 1:length(sig2)) = sig2;
source_signal(3, 1:length(sig3)) = sig3;

% get distributed source signals (this automatically returns a weighted
% source signal for each grid point that forms part of the source)
source.p = karray.getDistributedSourceSignal(kgrid, source_signal);

% distance between the centre of the source and the sensor
source_sensor_distance = 10;    % [grid points]

% define a single sensor point
sensor.mask = zeros(Nx, Nx);
sensor.mask(Nx/2 - source_sensor_distance, Nx/2) = 1;

% run k-Wave simulation (no sensor is used for this example) sensor added
sensor_data_2D = kspaceFirstOrder2D(kgrid, medium, source, sensor);

% time array
dt = 2e-9;                      % [s]
t_end = 300e-9;                 % [s]

% computation settings
input_args = {'DataCast', 'single'};

% plot the time signals recorded in each dimension
figure;
[t_sc, t_scale, t_prefix] = scaleSI(t_end);
plot(kgrid.t_array * t_scale, sensor_data_2D ./ max(abs(sensor_data_2D)), 'r-');
xlabel(['Time [' t_prefix 's]']);
ylabel('Recorded Pressure [au]');
axis tight;

% create pml mask (default size in 2D is 20 grid points)
pml_size = 20;
pml_mask = false(Nx, Ny);
pml_mask(1:pml_size, :) = 1;
pml_mask(:, 1:pml_size) = 1;
pml_mask(end - pml_size + 1:end, :) = 1;
pml_mask(:, end - pml_size + 1:end) = 1;

% plot source and pml masks
figure;
imagesc(kgrid.y_vec, kgrid.x_vec, source.p_mask | pml_mask);
axis image;
colormap(flipud(gray));

% overlay the physical source positions
hold on;
karray.plotArray(false);
