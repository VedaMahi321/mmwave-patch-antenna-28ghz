function UI = ReadUI(files, path, freq, varargin)
% READUI  Read openEMS voltage/current probe files in MATLAB.
%
% Same calling form as the openEMS interface function of this name; it is
% placed earlier on the path because MATLAB's load() treats the
% extension-less probe files as MAT-files. This version reads them as text
% and computes the single-sided DFT used by openEMS
% (X(f) = 2 * sum x(t) exp(-j 2 pi f t) dt). Only the pulse signal type is
% handled; extra arguments are ignored.

if nargin < 2, path = ''; end
if ischar(files), files = {files}; end
UI.TD = {};
UI.FD = {};
for n = 1:numel(files)
    tmp = readmatrix(fullfile(path, files{n}), 'FileType', 'text', ...
                     'CommentStyle', '%', 'Delimiter', '\t');
    t = tmp(:,1).';
    val = tmp(:,2).';
    UI.TD{n}.t = t;
    UI.TD{n}.val = val;
    if size(tmp, 2) > 2
        UI.TD{n}.additional = tmp(:,3:end).';
    end
    dt = t(2) - t(1);
    UI.FD{n}.f = freq;
    UI.FD{n}.val = 2 * dt * (val * exp(-1j*2*pi*t(:)*freq(:).'));
end
end
