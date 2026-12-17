function run_one(variant, rf)
% openEMS Matlab interface: set OPENEMS_MATLAB to its folder or put it on the path
if ~isempty(getenv('OPENEMS_MATLAB')), addpath(getenv('OPENEMS_MATLAB')); end
addpath(fileparts(mfilename('fullpath')));
t = tic;
res = lw_tile_sim(variant, rf, runs_root(), false);
fprintf('DONE %s rf=%g cells=%d time=%.1f min\n', variant, rf, res.ncells, toc(t)/60);
fprintf('ZL(28GHz)=%.2f ohm\n', real(res.ZL(find(res.f>=28e9,1))));
fprintf('S11 min %.2f dB at %.2f GHz\n', min(20*log10(abs(res.s11))), res.f(find(abs(res.s11)==min(abs(res.s11)),1))/1e9);
disp([res.ff'/1e9 10*log10(res.Dmax') res.eff_rad' res.G_dBi' res.Greal_dBi' res.theta_peak_xz']);
end

function d = runs_root()
% run folder: LW_RUNS if set, else a folder in tempdir
d = getenv('LW_RUNS');
if isempty(d), d = fullfile(tempdir, 'lw_tile'); end
end
