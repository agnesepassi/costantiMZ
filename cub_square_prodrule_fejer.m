
function rule=cub_square_prodrule_fejer(card_rule,fejer_type)

%--------------------------------------------------------------------------
% OBJECT:
%--------------------------------------------------------------------------
% Tensorial Fejer type rule on the square [-1,1]^2.
% The variable "fejer_type" may assume values
%
% 1: Fejer I, 2: Fejer II, 3: Clenshaw-Curtis.
%
% If "fejer_type" is not declared, the Clenshaw-Curtis case will be
% considered.
%
% The variable "card_rule" is the cardinality of the 1D rule on which the
% rule on the square is based.
%--------------------------------------------------------------------------
% Related paper:
%--------------------------------------------------------------------------
% "Integration and differentiation by orthogonal moments"
% L. Rinaldi, A. Sommariva and M. Vianello
%--------------------------------------------------------------------------
% Tests.
%--------------------------------------------------------------------------
% Tested on Matlab R2024B, on a PC running Intel(R) N150 (800 MHz) with 16
% GB of RAM.
%--------------------------------------------------------------------------
% License:
%--------------------------------------------------------------------------
% Copyright (C) 2026 Agnese Passi, Laura Rinaldi, Alvise Sommariva, 
%                    Marco Vianello.
%
% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 3 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program; if not, write to the Free Software
% Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307 USA
%
% Authors:
% Agnese Passi
% Laura Rinaldi    <laura.rinaldi@unipd.it>
% Alvise Sommariva <alvise@math.unipd.it>
% Marco Vianello   <marcov@math.unipd.it>
%
% Date: February 4, 2026
%--------------------------------------------------------------------------

if nargin < 1, card_rule=10; end
if nargin < 2, fejer_type=3; end % default value

xw=cub_interval_fejer(card_rule,fejer_type);
yw=xw;

[X,Y]=meshgrid(xw(:,1),yw(:,1));
[WX,WY]=meshgrid(xw(:,2),yw(:,2));

rule=[X(:) Y(:) (WX(:)).*(WY(:))];





