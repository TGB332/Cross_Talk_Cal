close all;
clear;
clc;
warning off;
format long;

% --- EDIT THESE VARIABLES ---
reference_temp = 25;
use_temp_source = "PCB";
% --- DO NOT EDIT BELOW HERE ---

channels = {"TBL", "SWY", "DRG"};

% Read csv files
files = dir("*.csv");

if isempty(files)
  error("No csv files found");
end

data_raw = struct();

for i = 1:length(files)
  fname = files(i).name;

  if ~isempty(strfind(fname,"_THERM"))
    channel = "THERM";
  elseif ~isempty(strfind(fname,"_TBL"))
    channel = "TBL";
  elseif ~isempty(strfind(fname,"_SWY"))
    channel = "SWY";
  elseif ~isempty(strfind(fname,"_DRG"))
    channel = "DRG";
  else
    continue;
  end

  D = read_csv(fname);

  % If this channel does not exist yet, create empty struct array
  if ~isfield(data_raw, channel)
    data_raw.(channel) = struct([]);
  end

  % Append new file as next element
  idx = length(data_raw.(channel)) + 1;

  data_raw.(channel)(idx).filename = fname;
  data_raw.(channel)(idx).pressure = D.pressure(:);
  data_raw.(channel)(idx).strain_TBL = D.strain_TBL(:);
  data_raw.(channel)(idx).strain_SWY = D.strain_SWY(:);
  data_raw.(channel)(idx).strain_DRG = D.strain_DRG(:);
  data_raw.(channel)(idx).temp_steel = D.temp_steel(:);
  data_raw.(channel)(idx).temp_PCB = D.temp_PCB(:);
end

% Generate thermal calibration
thermal = struct();

temp_field = "";
if strcmp(use_temp_source,"STEEL")
  temp_field = "temp_steel";
elseif strcmp(use_temp_source,"PCB")
  temp_field = "temp_PCB";
else
  error("Invalid temperature source selection.");
end

T = data_raw.THERM.(temp_field);
T_x_100 = T * 100;

for c = 1:length(channels)
  ch = channels{c};

  strain = data_raw.THERM.(["strain_", ch]);

  % Fit best polynomial
  [coeffs_fitted, order, R2] = fit_poly(T_x_100, strain);

  coeffs = coeffs_fitted;
  coeffs(end) = coeffs_fitted(end) - polyval(coeffs_fitted, reference_temp*100);

  % Store data
  thermal.(ch).coeffs_fitted = coeffs_fitted;
  thermal.(ch).coeffs = coeffs;
  thermal.(ch).order = order;
  thermal.(ch).R2 = R2;

  % Plot graphs
  TC_strain = strain - polyval(coeffs, T_x_100);
  figure('Name', ['Thermal Calibration - ', ch]);
  hold on;
  plot(T, strain, 'r.', 'DisplayName', 'Raw');
  plot(T, TC_strain, 'b.', 'DisplayName', 'Thermally Corrected');
  xlabel([use_temp_source, ' Temperature (°C)']);
  ylabel('Strain (bits)');
  legend('Location','best');
  hold off;
end

% Display thermal calibration
for c = 1:length(channels)
  ch = channels{c};
  p = thermal.(ch).coeffs;
  order = thermal.(ch).order;
  R2 = thermal.(ch).R2;

  fprintf("%s THERMAL CALIBRATION (Order %d, R2 = %.6f):\n", ch, order, R2);

  degs = order:-1:0;
  terms = cell(1, numel(p));

  for i = 1:numel(p)
    c = p(i);
    d = degs(i);

    if d == 0
      terms{i} = sprintf("%.50f", c);
    elseif d == 1
      terms{i} = sprintf("%.50f * (TEMP_%s_C_x100)", c, use_temp_source);
    else
      terms{i} = sprintf("%.50f * pow((TEMP_%s_C_x100), %d)", c, use_temp_source, d);
    end
  end

  therm_string = strjoin(terms, " + ");

  fprintf("#define %s_%s_TEMP_EQ(TEMP_%s_C_x100) (-(%s))\n", ch, use_temp_source, use_temp_source, therm_string);
  fprintf("\n");
end

% Thermally correct the mechanical data
data_TC = struct();

for i = 1:length(channels)
  file_ch = channels{i};

  for j = 1:length(channels)
    strain_ch = channels{j};

    % Thermally correct strain
    raw_strain = data_raw.(file_ch).(["strain_", strain_ch]);
    temp = data_raw.(file_ch).(temp_field) * 100;

    therm_coeffs = thermal.(strain_ch).coeffs;
    delta_adj = polyval(therm_coeffs, temp);

    data_TC.(file_ch).(["strain_", strain_ch]) = raw_strain - delta_adj;

    % Copy over other data
    data_TC.(file_ch).filename = data_raw.(file_ch).filename;
    data_TC.(file_ch).pressure = data_raw.(file_ch).pressure;
    data_TC.(file_ch).temp_steel = data_raw.(file_ch).temp_steel;
    data_TC.(file_ch).temp_PCB = data_raw.(file_ch).temp_PCB;
  end
end

% Generate cross talk calibrations
channels = {"TBL", "SWY", "DRG"};
n_min = min([length(data_TC.TBL(1).strain_TBL), length(data_TC.SWY(1).strain_TBL), length(data_TC.DRG(1).strain_TBL)]);

data_resampled_TC = struct();

for i = 1:length(channels)
  ch = channels{i};

  if ~isfield(data_TC, ch)
    continue;
  end

  n_files = length(data_TC.(ch));

  for k = 1:n_files

    % Create struct entry
    % Resample all vector signals to n_min
    data_resampled_TC.(ch)(k).pressure = ...
    resample(data_TC.(ch)(k).pressure, n_min);

    data_resampled_TC.(ch)(k).strain_TBL = ...
    resample(data_TC.(ch)(k).strain_TBL, n_min);

    data_resampled_TC.(ch)(k).strain_SWY = ...
    resample(data_TC.(ch)(k).strain_SWY, n_min);

    data_resampled_TC.(ch)(k).strain_DRG = ...
    resample(data_TC.(ch)(k).strain_DRG, n_min);

    data_resampled_TC.(ch)(k).temp_steel = ...
    resample(data_raw.(ch)(k).temp_steel, n_min);

    data_resampled_TC.(ch)(k).temp_PCB = ...
    resample(data_raw.(ch)(k).temp_PCB, n_min);
  end
end

% --- Generate cross talk calibrations ---
% For each target channel, the correction is fitted from the two files where
% the target is NOT the loaded channel, as a function of the other two channels.
crosstalk = struct();

for c = 1:length(channels)
  tgt = channels{c};
  others = channels(~strcmp(channels, tgt));   % keeps TBL, SWY, DRG order
  var1 = others{1};
  var2 = others{2};

  dz = [];
  x = [];
  y = [];

  for k = 1:length(others)
    src = others{k};                           % file where 'src' is loaded
    R = data_resampled_TC.(src)(1);

    strain_tgt = R.(["strain_", tgt]);
    dz = [dz; strain_tgt - strain_tgt(1)];
    x  = [x;  R.(["strain_", var1])];
    y  = [y;  R.(["strain_", var2])];
  end

  [coeffs, R2] = fit_2D_surface(x, y, dz);

  crosstalk.(tgt).vars = {var1, var2};
  crosstalk.(tgt).x = x;
  crosstalk.(tgt).y = y;
  crosstalk.(tgt).dz = dz;
  crosstalk.(tgt).coeffs = coeffs;
  crosstalk.(tgt).R2 = R2;
end

% Plot cross talk graphs
figure();
plot_colors = {"b.", "r.", "g."};

for c = 1:length(channels)
  tgt = channels{c};
  CT = crosstalk.(tgt);

  subplot(1,3,c); hold on;
  scatter3(CT.x, CT.y, CT.dz, plot_colors{c});
  [Xgrid, Ygrid] = meshgrid(linspace(min(CT.x), max(CT.x), 30), ...
                            linspace(min(CT.y), max(CT.y), 30));
  Zgrid = eval_2D_surface(CT.coeffs, Xgrid, Ygrid);
  mesh(Xgrid, Ygrid, Zgrid, "EdgeColor","k","FaceAlpha",0.3);
  xlabel(CT.vars{1}); ylabel(CT.vars{2}); zlabel(["Δ", tgt]);
  title(sprintf("Δ%s = f(%s,%s)", tgt, CT.vars{1}, CT.vars{2}));
end

% Load calibration
mechanical = struct();

for c = 1:length(channels)
  ch = channels{c};

  pressure = data_TC.(ch).pressure;
  TC_strain = data_TC.(ch).(["strain_", ch]);

  % Force calculation
  force = (((pressure - pressure(1)) * 1e5) .* (pi/4 * (44.45e-3)^2)) / 9.81;

  % Fit best polynomial
  [coeffs, order, R2] = fit_poly(TC_strain, force);

  % Store data
  mechanical.(ch).coeffs = coeffs;
  mechanical.(ch).order = order;
  mechanical.(ch).R2 = R2;

  % Plot graphs
  fitted_force = polyval(coeffs, TC_strain);
  raw_strain = data_raw.(ch).(["strain_", ch]);

  figure('Name', ['Mechanical Calibration - ', ch]);
  hold on;
  plot(raw_strain, force, 'r.', 'DisplayName', 'Raw');
  plot(TC_strain, force, 'b.', 'DisplayName', 'Thermally Corrected');
  plot(TC_strain, fitted_force, 'g.', 'DisplayName', 'Fitted Curve');
  xlabel('Strain (bits)');
  ylabel('Force (kg)');
  legend('Location','best');
  hold off;
end

% --- Format cross talk calibrations for output ---
for c = 1:length(channels)
  tgt = channels{c};
  CT = crosstalk.(tgt);
  crosstalk.(tgt).str = surface_to_string(CT.coeffs, CT.vars{1}, CT.vars{2}, 60);
end

% Display cross talk calibrations
printf("CROSS TALK CALIBRATIONS\n");
for c = 1:length(channels)
  tgt = channels{c};
  printf("Corrected %s = strain_%s_bits - (%s)   (R²=%.4f)\n\n", ...
         tgt, tgt, crosstalk.(tgt).str, crosstalk.(tgt).R2);
end

% Display mechanical calibration functions
disp("MECHANICAL CALIBRATION FUNCTIONS");
for c = 1:length(channels)
  ch = channels{c};
  p = mechanical.(ch).coeffs;
  order = mechanical.(ch).order;
  R2 = mechanical.(ch).R2;

  fprintf("%s MECHANICAL CALIBRATION (Order %d, R2 = %.6f):\n", ch, order, R2);

  degs = order:-1:0;
  terms = cell(1, numel(p));

  for i = 1:numel(p)
    c = p(i);
    d = degs(i);

    if d == 0
      terms{i} = sprintf("%.50f", c);
    elseif d == 1
      terms{i} = sprintf("%.50f * (strain_%s_bits)", c, ch);
    else
      terms{i} = sprintf("%.50f * pow((strain_%s_bits), %d)", c, ch, d);
    end
  end

  mech_string = strjoin(terms, " + ");

  fprintf("#define %s_CROSSTALK_EQ(strain_TBL_bits) (%s)\n", ch, mech_string);
  fprintf("\n");
end

% Export to txt file
txt_calibration_name = input("ENTER CALIBRATION NAME (eg. TBXXX_CAL_XXMM_VX): ", 's');
txt_author = input("ENTER AUTHOR: ", 's');
txt_stickout = input("ENTER STICKOUT (MM): ", 's');
fprintf("\n");

text_file_name = sprintf("%s.txt", upper(txt_calibration_name));
fid = fopen(text_file_name, "w");
fprintf(fid, "%s\n", upper(txt_calibration_name));
fprintf(fid, "DATE: %s\n", date());
fprintf(fid, "AUTHOR: %s\n", upper(txt_author));
fprintf(fid, "REFERENCE TEMPERATURE USED: %d°C\n", reference_temp);
fprintf(fid, "STICKOUT: %s MM\n", upper(txt_stickout));

fprintf(fid, "FILES USED: ");
for i = 1:length(files)
  if i == length(files)
    fprintf(fid, "%s\n", files(i).name);
  else
    fprintf(fid, "%s, ", files(i).name);
  end
end

fprintf(fid, "\nTHERMAL CALIBRATIONS\n");
for c = 1:length(channels)
  ch = channels{c};
  p = thermal.(ch).coeffs;
  order = thermal.(ch).order;
  degs = order:-1:0;
  terms = cell(1, numel(p));
  for i = 1:numel(p)
    c = p(i);
    d = degs(i);

    if d == 0
      terms{i} = sprintf("%.60f", c);
    elseif d == 1
      terms{i} = sprintf("%.60f * (TEMP_%s_C_x100)", c, use_temp_source);
    else
      terms{i} = sprintf("%.60f * pow((TEMP_%s_C_x100), %d)", c, use_temp_source, d);
    end
  end

  therm_string = strjoin(terms, " + ");
  therm_string = strrep(therm_string, "+ -", "- ");

  fprintf(fid, "%s:\n", ch);
  fprintf(fid, "#define %s_%s_TEMP_EQ(TEMP_%s_C_x100) (-(%s))\n\n", ch, use_temp_source, use_temp_source, therm_string);
end

fprintf(fid, "\nLOAD CALIBRATIONS\n");
for c = 1:length(channels)
  ch = channels{c};
  p = mechanical.(ch).coeffs;
  order = mechanical.(ch).order;
  degs = order:-1:0;
  terms = cell(1, numel(p));

  cross_talk_string = crosstalk.(ch).str;

  for i = 1:numel(p)
    c = p(i);
    d = degs(i);

    if d == 0
      terms{i} = sprintf("%.60f", c);
    elseif d == 1
      terms{i} = sprintf("%.60f * (strain_%s_bits - (%s))", c, ch, cross_talk_string);
    else
      terms{i} = sprintf("%.60f * pow((strain_%s_bits - (%s)), %d)", c, ch, cross_talk_string, d);
    end
  end

  mech_string = strjoin(terms, " + ");
  mech_string = strrep(mech_string, "+ -", "- ");

  fprintf(fid, "%s:\n", ch);
  fprintf(fid, "#define %s_CROSSTALK_EQ(strain_TBL_bits, strain_SWY_bits, strain_DRG_bits) (%s)\n\n", ch, mech_string);
end

% Commented-out to remove individual cross talk equations from being written to txt file
%fprintf(fid, "\nCROSS TALK CALIBRATIONS\n");
%for c = 1:length(channels)
%  fprintf(fid, "CORRECTED %s = strain_%s_bits - (%s)\n\n", channels{c}, channels{c}, crosstalk.(channels{c}).str);
%end

fclose(fid);
