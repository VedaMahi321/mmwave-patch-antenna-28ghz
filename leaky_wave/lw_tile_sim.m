function res = lw_tile_sim(variant, rf, sim_root, post_only)
% LW_TILE_SIM  openEMS model of the 28 GHz periodic-stub microstrip tile.
%
%   res = lw_tile_sim(variant, rf, sim_root, post_only)
%
%   variant : 'as_drawn'  stubs at z = 0.035 to 0.0685 mm, i.e. buried in the
%                         substrate just above the ground plane, as in the
%                         original model
%             'top'       same stubs on the top copper layer (z = h), touching
%                         the line
%             'line'      the bare line, no stubs (reference)
%             'top_term'  stubs on top, and the far end terminated in an
%                         ideal matched load: the line continues past
%                         x = 20 into the absorber, with a second
%                         (passive) port that measures the power it takes
%   rf      : mesh refinement factor (1 = default, 1.5 = finer)
%   sim_root: folder for the openEMS run files
%   post_only: true to skip the solver and only post-process
%
% Geometry (mm): substrate er 3.66, tan d 0.004, h 0.508, 20 x 8, ground
% under the whole tile, 1.1 mm line along x on y = 3.45..4.55, six copper
% stubs 2.4 x 1.5 mm at x = 2.5, 5, ..., 15 alternating between
% y = 4.05..5.55 and y = 2.75..4.25. One microstrip port at x = 0 (a matched
% feed line continues into the absorber at x < 0); the far end of the line at
% x = 20 is open.
%
% Needs the openEMS Matlab interface on the path (openEMS/matlab).

if nargin < 2 || isempty(rf), rf = 1; end
if nargin < 3 || isempty(sim_root), sim_root = fullfile(tempdir, 'lw_tile'); end
if nargin < 4, post_only = false; end

physical_constants;
unit = 1e-3;                          % mm

% ---- geometry -----------------------------------------------------------
h      = 0.508;  er = 3.66;  tand = 0.004;
sub_x  = [0 20]; sub_y = [0 8];
line_y = [3.45 4.55];
t_cu   = 35e-6;  sigma_cu = 5.8e7;
stub_x = [2.5 5 7.5 10 12.5 15];
stub_y = {[4.05 5.55], [2.75 4.25], [4.05 5.55], [2.75 4.25], [4.05 5.55], [2.75 4.25]};
stub_w = 2.4;
lead   = 6;                           % matched feed line into the absorber
term   = endsWith(variant, '_term');  % far end matched instead of open
x_end  = sub_x(2) + term*lead;        % substrate and ground run on under the load line

% ---- excitation ---------------------------------------------------------
f0 = 30e9; fc = 9e9;                  % covers 21 to 39 GHz
FDTD = InitFDTD('NrTs', 400000, 'EndCriteria', 1e-5);
FDTD = SetGaussExcite(FDTD, f0, fc);
FDTD = SetBoundaryCond(FDTD, {'PML_8' 'PML_8' 'PML_8' 'PML_8' 'PML_8' 'PML_8'});

CSX = InitCSX();
kappa = 2*pi*28e9*EPS0*er*tand;       % loss tangent matched at 28 GHz
CSX = AddMaterial(CSX, 'RO4350');
CSX = SetMaterialProperty(CSX, 'RO4350', 'Epsilon', er, 'Kappa', kappa);
CSX = AddBox(CSX, 'RO4350', 0, [-lead sub_y(1) 0], [x_end sub_y(2) h]);

if endsWith(variant, '_pec')
    CSX = AddMetal(CSX, 'cu');        % diagnostic: perfect conductor instead of the copper sheet model
else
    CSX = AddConductingSheet(CSX, 'cu', sigma_cu, t_cu);
end
CSX = AddBox(CSX, 'cu', 10, [-lead sub_y(1) 0], [x_end sub_y(2) 0]);              % ground
CSX = AddBox(CSX, 'cu', 10, [0 line_y(1) h], [sub_x(2) line_y(2) h]);           % line

z_stub = [];
if strcmp(variant, 'as_drawn')
    % 33.5 um copper at z = 0.035..0.0685 mm, modelled as a conducting
    % sheet on the first substrate mesh line (z = h/8 = 0.0635 mm, inside
    % that copper span). A sheet at the mid-height (0.0518 mm) adds a
    % 0.012 mm cell and the field energy then stopped decaying.
    zs = h/ceil(8*rf);
    for k = 1:numel(stub_x)
        CSX = AddBox(CSX, 'cu', 10, [stub_x(k) stub_y{k}(1) zs], ...
                                    [stub_x(k)+stub_w stub_y{k}(2) zs]);
    end
    z_stub = zs;
elseif any(strcmp(variant, {'top', 'top_term'}))
    for k = 1:numel(stub_x)
        CSX = AddBox(CSX, 'cu', 10, [stub_x(k) stub_y{k}(1) h], ...
                                    [stub_x(k)+stub_w stub_y{k}(2) h]);
    end
end

% ---- mesh ---------------------------------------------------------------
lam_min = c0/(f0+fc)/unit;            % free-space wavelength at 39 GHz
res_air = lam_min/20/rf;
res_met = 0.15/rf;                    % metal region (lambda/27 in the substrate at 39 GHz)
third   = res_met/3;
xm = [-lead 0 sub_x(2) x_end];
for k = 1:numel(stub_x), xm = [xm stub_x(k) stub_x(k)+stub_w]; end %#ok<AGROW>
% thirds rule at both line edges (1/3 cell inside the metal, 2/3 outside)
ym = [sub_y line_y(1)+third*[1 -2] line_y(2)+third*[-1 2] line_y(1)-1.5 line_y(2)+1.5];
for k = 1:numel(stub_y), ym = [ym stub_y{k}]; end %#ok<AGROW>
zm = [linspace(0, h, 1+ceil(8*rf)) z_stub h+[0.3 0.8 1.5]];

pad_xy = 5; pad_z = 5;
% fine lines over the copper, then graded out to the absorber
mesh.x = SmoothMeshLines(unique(xm), res_met, 1.3);
if ~term, mesh.x = SmoothMeshLines([mesh.x sub_x(2)+pad_xy], res_air, 1.3); end
mesh.y = SmoothMeshLines(unique(ym), res_met, 1.3);
mesh.y = SmoothMeshLines([sub_y(1)-pad_xy mesh.y sub_y(2)+pad_xy], res_air, 1.3);
mesh.z = SmoothMeshLines(unique(zm), res_met, 1.2);
mesh.z = SmoothMeshLines([-pad_z mesh.z h+pad_z+2], res_air, 1.3);

% x-min: the feed line runs into the PML inside the mesh (first 8 cells);
% all other sides get 8 extra cells for the PML
mesh = AddPML(mesh, [0 8*~term 8 8 8 8]);   % with a load the load line runs into the x-max PML too
CSX  = DefineRectGrid(CSX, unit, mesh);

% ---- port: microstrip from x = -lead to 0. Probes sit 2 mm inside the
% uniform feed line; the reference plane is moved to x = 0 in calcPort.
CSX = AddMetal(CSX, 'PEC');
[CSX, port] = AddMSLPort(CSX, 999, 1, 'PEC', [-lead line_y(1) h], [0 line_y(2) 0], ...
    0, [0 0 -1], 'ExcitePort', true, 'FeedShift', 2.0, 'MeasPlaneShift', lead-2);
if term
    % passive port on the load line, x = 20..26 into the absorber
    [CSX, port2] = AddMSLPort(CSX, 999, 2, 'PEC', [x_end line_y(1) h], [sub_x(2) line_y(2) 0], ...
        0, [0 0 -1], 'MeasPlaneShift', lead-2);
end

% NF2FF box: 4 cells inside the PML on five sides. The face at x = 0 is left
% open, as in the original model whose radiation box started at the port
% plane; a closed face would cut the feed line and count the guided feed
% power as (negative) radiation.
nf_start = [0            mesh.y(8+4)   mesh.z(8+4)];
nf_stop  = [mesh.x(end-8-4) mesh.y(end-8-4) mesh.z(end-8-4)];
nf_dirs  = [0 1 1 1 1 1];
if term, nf_stop(1) = sub_x(2) + 2; nf_dirs(2) = 0; end   % load line leaves through an open face too
[CSX, nf2ff] = CreateNF2FFBox(CSX, 'nf2ff', nf_start, nf_stop, 'Directions', nf_dirs);

sim_path = fullfile(sim_root, sprintf('%s_rf%g', variant, rf));
if ~post_only
    if exist(sim_path, 'dir'), rmdir(sim_path, 's'); end
    mkdir(sim_path);
    WriteOpenEMS(fullfile(sim_path, 'tile.xml'), FDTD, CSX);
    RunOpenEMS(sim_path, 'tile.xml', '--numThreads=8');
end

% ---- post-processing ----------------------------------------------------
do_ff = ~endsWith(variant, '_pec');
f = linspace(24e9, 36e9, 241);
port = calcPort(port, sim_path, f, 'RefImpedance', 50, 'RefPlaneShift', lead);
s11  = port.uf.ref ./ port.uf.inc;

res.variant = variant; res.rf = rf; res.f = f;
res.s11 = s11;
res.zin = port.uf.tot ./ port.if.tot;
res.ZL  = port.ZL;                    % characteristic impedance of the feed line
res.beta = port.beta;                 % propagation constant of the feed line
res.P_inc = port.P_inc; res.P_acc = port.P_acc;
res.ncells = numel(mesh.x)*numel(mesh.y)*numel(mesh.z);
if term
    port2 = calcPort(port2, sim_path, f, 'RefImpedance', 50, 'RefPlaneShift', lead);
    % port 2 points back towards the tile (-x), so the wave arriving at the
    % load is its reflected wave
    res.s21 = port2.uf.ref ./ port.uf.inc;   % wave reaching the load
    res.P_load = port2.P_ref;                 % power taken by the load
else
    res.s21 = nan(size(f)); res.P_load = zeros(size(f));
end

if ~do_ff, save(fullfile(sim_path, 'result.mat'), 'res'); return; end
ff = [26 28 30 32 34]*1e9;
th = (-180:1:180)*pi/180;
res.ff = ff;
for k = 1:numel(ff)
    nf = CalcNF2FF(nf2ff, sim_path, ff(k), th, [0 90]*pi/180, ...
                   'Mode', 0, 'Outfile', sprintf('ff_%g.h5', ff(k)/1e9));
    [~, i] = min(abs(f - ff(k)));
    res.Prad(k) = nf.Prad;
    res.Dmax(k) = nf.Dmax;
    res.Pacc_ff(k) = port.P_acc(i);
    res.Pinc_ff(k) = port.P_inc(i);
    res.Pload_ff(k) = res.P_load(i);
    Enorm = nf.E_norm{1};
    D = (Enorm/max(Enorm(:))).^2 * nf.Dmax;
    res.D_xz(:,k) = D(:,1);            % phi = 0 cut (contains the line axis)
    res.D_yz(:,k) = D(:,2);            % phi = 90 cut
    [~, imax] = max(D(:,1));
    res.theta_peak_xz(k) = th(imax)*180/pi;
end
res.theta = th*180/pi;
res.eff_rad   = res.Prad ./ res.Pacc_ff;                % radiation efficiency
res.G_dBi     = 10*log10(res.Dmax .* res.eff_rad);      % IEEE gain
res.Greal_dBi = 10*log10(res.Dmax .* res.Prad ./ res.Pinc_ff);  % realized gain
save(fullfile(sim_path, 'result.mat'), 'res');
end
