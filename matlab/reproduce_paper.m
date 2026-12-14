% REPRODUCE_PAPER  Regenerate the manuscript figures and tables in matlab/figures.
%   Run from this folder:  matlab -batch reproduce_paper
%   Writes fig_boundary.pdf (Fig. 1), fig_radial_performance.pdf (Fig. 2),
%   fig_boundary_effort.pdf (Fig. 3), fig_so4.pdf (Fig. 4), fig_benchmarks.pdf (Fig. 5),
%   the supplementary fig_settling.pdf and fig_so3.pdf, and the CSV tables, among them
%   direct_benchmarks.csv (Table 1).
clc; close all;
results = run_all_studies(true, true); %#ok<NASGU>
