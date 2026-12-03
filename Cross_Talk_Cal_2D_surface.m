close all;
clear;
clc;
warning off;
format long;

1;

% Input variables
reference_temp = 25;
use_temp_source = "PCB";

% Read csv function
function D = read_csv(file_name)
  fid = fopen(file_name,"r");

  if fid < 0
    error("Cannot open file: %s", file_name);
  end

  % Skip header line
  header = fgetl(fid);

  % Full format string covering all columns
  fmt = "%s %s %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f %f";

  raw = textscan(fid, fmt, "Delimiter", ",");
  fclose(fid);

  D.pressure = raw{3};
  D.strain_TBL = raw{9};
  D.strain_SWY = raw{10};
  D.strain_DRG = raw{11};
  D.temp_steel = raw{18};
  D.temp_PCB   = raw{19};
end

% Fit polynomial function
function [coeffs, best_order, best_R2] = fit_poly_delta(X, Y)
  best_R2 = -Inf;
  best_order = 1;
  coeffs = [];

  for order = 1:3
    p = polyfit(X, Y, order);
    yhat = polyval(p, X);
    SSres = sum((Y - yhat).^2);
    SStot = sum((Y - mean(Y)).^2);

    if SStot == 0
      R2 = 1;
    else
      R2 = 1 - SSres / SStot;
    end

    if R2 > best_R2
      best_R2 = R2;
      best_order = order;
      coeffs = p;
      if R2 >= 0.999
        break;
      end
    end
  end
end

% Resample data function
function resampled_data = resample(y, n_new)
  y = y(:);
  n_old = length(y);

  x_old = linspace(0,1,n_old);
  x_new = linspace(0,1,n_new);

  resampled_data = interp1(x_old, y, x_new, 'linear');
  resampled_data = resampled_data(:);
end

% Fit 2D surface function
function [model_str, coeffs, R2] = fit_2D_surface(x, y, z, var1, var2)
  % Design matrix up to quadratic terms
  Xmat = [ones(size(x)), x, y, x.^2, x.*y, y.^2];
  coeffs = Xmat \ z;

  % Predictions
  zhat = Xmat * coeffs;

  % R²
  ss_res = sum((z - zhat).^2);
  ss_tot = sum((z - mean(z)).^2);
  R2 = 1 - ss_res/ss_tot;

  % Readable string (12 decimals, decimal format)
  model_str = sprintf("%.60f + %.60f * strain_%s_bits + %.60f * strain_%s_bits + %.60f * pow((strain_%s_bits), 2) + %.60f * strain_%s_bits * strain_%s_bits + %.60f * pow((strain_%s_bits), 2)", ...
  coeffs(1), coeffs(2), var1, coeffs(3), var2, ...
  coeffs(4), var1, coeffs(5), var1, var2, coeffs(6), var2);
end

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

% --- Load all three files ---
TBL_T = data_resampled_TC.TBL(1).strain_TBL;
Sway_T = data_resampled_TC.TBL(1).strain_SWY;
Drag_T = data_resampled_TC.TBL(1).strain_DRG;

TBL_S = data_resampled_TC.SWY(1).strain_TBL;
Sway_S = data_resampled_TC.SWY(1).strain_SWY;
Drag_S = data_resampled_TC.SWY(1).strain_DRG;

TBL_D = data_resampled_TC.DRG(1).strain_TBL;
Sway_D = data_resampled_TC.DRG(1).strain_SWY;
Drag_D = data_resampled_TC.DRG(1).strain_DRG;

% --- Build correction models ---
% TBL
dT_S = TBL_S - TBL_S(1);
dT_D = TBL_D - TBL_D(1);
dT = [dT_S; dT_D];
Xs = [Sway_S; Sway_D];
Ys = [Drag_S; Drag_D];
[f_TBL_str, f_TBL_coeffs, R2_TBL] = fit_2D_surface(Xs, Ys, dT, "SWY", "DRG");
f_TBL_str = strrep(f_TBL_str, "+ -", "- ");

% SWY
dS_T = Sway_T - Sway_T(1);
dS_D = Sway_D - Sway_D(1);
dS = [dS_T; dS_D];
Xt = [TBL_T; TBL_D];
Yt = [Drag_T; Drag_D];
[f_SWY_str, f_SWY_coeffs, R2_SWY] = fit_2D_surface(Xt, Yt, dS, "TBL", "DRG");
f_SWY_str = strrep(f_SWY_str, "+ -", "- ");

% DRG
dD_T = Drag_T - Drag_T(1);
dD_S = Drag_S - Drag_S(1);
dD = [dD_T; dD_S];
Xt2 = [TBL_T; TBL_S];
Yt2 = [Sway_T; Sway_S];
[f_DRG_str, f_DRG_coeffs, R2_DRG] = fit_2D_surface(Xt2, Yt2, dD, "TBL", "SWY");
f_DRG_str = strrep(f_DRG_str, "+ -", "- ");

% Display cross talk calibrations
printf("CROSS TALK CALIBRATIONS\n");
printf("Corrected TBL = strain_TBL_bits - (%s)   (R²=%.4f)\n\n", f_TBL_str, R2_TBL);
printf("Corrected SWY = strain_SWY_bits - (%s)   (R²=%.4f)\n\n", f_SWY_str, R2_SWY);
printf("Corrected DRG = strain_DRG_bits - (%s)   (R²=%.4f)\n\n", f_DRG_str, R2_DRG);

% Plot cross talk graphs
figure();

% TBL correction surface
subplot(1,3,1); hold on;
scatter3(Xs, Ys, dT, "b.");
[Xgrid, Ygrid] = meshgrid(linspace(min(Xs), max(Xs), 30), ...
linspace(min(Ys), max(Ys), 30));
Zgrid = f_TBL_coeffs(1) + f_TBL_coeffs(2)*Xgrid + f_TBL_coeffs(3)*Ygrid + ...
f_TBL_coeffs(4)*Xgrid.^2 + f_TBL_coeffs(5)*Xgrid.*Ygrid + ...
f_TBL_coeffs(6)*Ygrid.^2;
mesh(Xgrid, Ygrid, Zgrid, "EdgeColor","k","FaceAlpha",0.3);
xlabel("SWY"); ylabel("DRG"); zlabel("ΔTBL");
title("ΔTBL = f(SWY,DRG)");

% SWY correction surface
subplot(1,3,2); hold on;
scatter3(Xt, Yt, dS, "r.");
[Xgrid, Ygrid] = meshgrid(linspace(min(Xt), max(Xt), 30), ...
linspace(min(Yt), max(Yt), 30));
Zgrid = f_SWY_coeffs(1) + f_SWY_coeffs(2)*Xgrid + f_SWY_coeffs(3)*Ygrid + ...
f_SWY_coeffs(4)*Xgrid.^2 + f_SWY_coeffs(5)*Xgrid.*Ygrid + ...
f_SWY_coeffs(6)*Ygrid.^2;
mesh(Xgrid, Ygrid, Zgrid, "EdgeColor","k","FaceAlpha",0.3);
xlabel("TBL"); ylabel("DRG"); zlabel("ΔSWY");
title("ΔSWY = f(TBL,DRG)");

% DRG correction surface
subplot(1,3,3); hold on;
scatter3(Xt2, Yt2, dD, "g.");
[Xgrid, Ygrid] = meshgrid(linspace(min(Xt2), max(Xt2), 30), ...
linspace(min(Yt2), max(Yt2), 30));
Zgrid = f_DRG_coeffs(1) + f_DRG_coeffs(2)*Xgrid + f_DRG_coeffs(3)*Ygrid + ...
f_DRG_coeffs(4)*Xgrid.^2 + f_DRG_coeffs(5)*Xgrid.*Ygrid + ...
f_DRG_coeffs(6)*Ygrid.^2;
mesh(Xgrid, Ygrid, Zgrid, "EdgeColor","k","FaceAlpha",0.3);
xlabel("TBL"); ylabel("SWY"); zlabel("ΔDRG");
title("ΔDRG = f(TBL,SWY)");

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

  if ch == "TBL"
    cross_talk_string = f_TBL_str;
  elseif ch == "SWY"
    cross_talk_string = f_SWY_str;
  else
    cross_talk_string = f_DRG_str;
  endif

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
%fprintf(fid, "CORRECTED TBL = strain_TBL_bits - (%s)\n\n", f_TBL_str);
%fprintf(fid, "CORRECTED SWY = strain_SWY_bits - (%s)\n\n", f_SWY_str);
%fprintf(fid, "CORRECTED DRG = strain_DRG_bits - (%s)\n\n", f_DRG_str);

fclose(fid);
