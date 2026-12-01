function dump_coords(fname, x, y, perline)
%DUMP_COORDS  Write a block of pgfplots coordinates to a text file.
%
%   DUMP_COORDS(FNAME, X, Y, PERLINE) writes the pairs (X(k),Y(k)) to the
%   text file FNAME in the form "(x,y) ", with 5 significant digits and
%   PERLINE pairs per line, that is as the argument of the pgfplots command
%   \addplot coordinates {...}. An existing file is overwritten.
%
%   FNAME     name of the output file, with its path
%   X, Y      vectors with the same number of elements
%   PERLINE   number of pairs written on each line
%
%   Used by bode_real_components.m, mc_example_pdfcdf.m and
%   mc_pce_resistor.m.

   fid = fopen(fname, 'w');
   for k = 1:numel(x)
      fprintf(fid, '(%.5g,%.5g) ', x(k), y(k));
      if mod(k, perline) == 0, fprintf(fid, '\n'); end
   end
   fprintf(fid, '\n');
   fclose(fid);
end
