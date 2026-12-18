% Fourier fit of the measured elastic flapping of blade 1 (HART-II BL), whose
% coefficients are in hart_ii_params.json5.
%
% DLR's measurements are not in the repository: install them with
% hart_data.py (see data/README.md). The table is blade1_flap_deflection.txt
% in the data directory ($HART2_DATA, else data/ next to this script):
% azimuth in degrees and the tip deflection.
clear all;
clc;

series_size = 8;

data_dir = getenv('HART2_DATA');
if isempty(data_dir)
    data_dir = fullfile(fileparts(mfilename('fullpath')), 'data');
end
table = readmatrix(fullfile(data_dir, 'blade1_flap_deflection.txt'), 'CommentStyle', '#');
psi = deg2rad(table(:, 1));
fit_data = atan(2/(1.575*100)*table(:, 2));

upper_bounds = zeros([(2*series_size + 2), 1]);
lower_bounds = zeros([(2*series_size + 2), 1]);
for i=1:(2*series_size + 2)
    upper_bounds(i) = inf;
    lower_bounds(i) = -inf;
end

upper_bounds(end) = 1.0;
lower_bounds(end) = 1.0;

fit_type = sprintf('fourier%d', series_size);

fit_options = fitoptions(fit_type, 'Lower', lower_bounds, 'Upper', upper_bounds);

curve_fit = fit(psi, fit_data, fit_type, fit_options);

fit_psi = linspace(0, 2*pi, 1000);

plot(rad2deg(psi), fit_data, 'r', rad2deg(fit_psi), curve_fit(fit_psi), 'b');

curve_fit
