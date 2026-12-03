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
