classdef ClothoidList < CurveBase
  % ClothoidList  A sequence of clothoids parametrized by the cumulated arc length.
  %
  % list = ClothoidList() is an empty list; the builders replace its content:
  %   list.build_G1(x, y [, theta])           G1 clothoids through the points
  %   list.build_G2(x, y, theta0, theta1)     G2 spline with assigned end angles (and curvatures, see build_G2)
  %   list.build_G2_cyclic(x, y)              periodic G2 spline
  %   list.build_G2_optimal(x, y, target)     G2 spline minimizing a functional
  %   list.build_G2_3arc(x0, y0, theta0, kappa0, x1, y1, theta1, kappa1) and the other G2 Hermite builders
  %
  % Files: list.save(filename) and list.load(filename [, tol]) in the format of the original toolbox,
  % list.export_table(filename) and list.import_table(filename) for an exact table of the parameters.
  %
  % On error a builder leaves the list empty or unchanged. Evaluation outside [0, L] extends the first or the last
  % segment, unless the list is closed (make_closed): then the abscissa is wrapped. The methods shared with
  % ClothoidCurve (eval, theta, kappa, translate, ...) are documented in CurveBase.

  methods
    function self = ClothoidList()
      self@CurveBase('ClothoidListMexWrapper');
      self.objectHandle = ClothoidListMexWrapper('new');
    end

    % -- Building segment by segment -----------------------------------------------------------------------------------

    function reserve(self, n)
      % list.reserve(n) makes room for n segments.
      ClothoidListMexWrapper('reserve', self.objectHandle, n);
    end

    function push_back(self, varargin)
      % list.push_back(C) appends a copy of the ClothoidCurve C.
      % list.push_back(x0, y0, theta0, kappa0, dkappa, L) appends the clothoid with the given parameters.
      % list.push_back(kappa0, dkappa, L) appends a clothoid starting at the end of the list (not empty).
      if nargin == 2 && isa(varargin{1}, 'ClothoidCurve')
        pars = num2cell(varargin{1}.get_pars());
        ClothoidListMexWrapper('push_back', self.objectHandle, pars{:});
      else
        ClothoidListMexWrapper('push_back', self.objectHandle, varargin{:});
      end
    end

    function push_back_G1(self, x1, y1, theta1)
      % list.push_back_G1(x1, y1, theta1) appends the G1 clothoid from the end of the list (not empty) to (x1, y1)
      % with angle theta1.
      ClothoidListMexWrapper('push_back_G1', self.objectHandle, x1, y1, theta1);
    end

    % -- Builders through points ---------------------------------------------------------------------------------------

    function build_G1(self, x, y, varargin)
      % list.build_G1(x, y, theta) joins the points (x(i), y(i)) with angles theta(i) by G1 clothoids.
      % list.build_G1(x, y) estimates the angles at the points with biarcs.
      ClothoidListMexWrapper('build_G1', self.objectHandle, x, y, varargin{:});
    end

    function build_G2(self, x, y, varargin)
      % list.build_G2(x, y, theta0, theta1) is the G2 spline through the points with the end angles theta0 and
      % theta1: one clothoid between consecutive points.
      % list.build_G2(x, y, theta0, kappa0, theta1, kappa1) also assigns the end curvatures: the first and the last
      % clothoid are replaced by three-arc G2 transitions.
      ClothoidListMexWrapper('build_G2', self.objectHandle, x, y, varargin{:});
    end

    function build_G2_cyclic(self, x, y)
      % list.build_G2_cyclic(x, y) is the periodic G2 spline through the points, marked as closed; the last point
      % must coincide with the first one.
      ClothoidListMexWrapper('build_G2_cyclic', self.objectHandle, x, y);
    end

    function build_G2_optimal(self, x, y, target)
      % list.build_G2_optimal(x, y, target) is the G2 spline through the points whose end angles minimize target:
      % 'min_end_dkappa', 'min_end_lengths', 'min_length', 'min_kappa2', 'min_dkappa2' or 'min_jerk2'.
      ClothoidListMexWrapper('build_G2_optimal', self.objectHandle, x, y, char(target));
    end

    % -- G2 Hermite builders -------------------------------------------------------------------------------------------

    function iter = build_G2_3arc(self, x0, y0, theta0, kappa0, x1, y1, theta1, kappa1)
      % iter = list.build_G2_3arc(x0, y0, theta0, kappa0, x1, y1, theta1, kappa1) joins the two states (position,
      % angle and curvature) with three clothoids; iter is the number of Newton steps.
      iter = ClothoidListMexWrapper('build_G2_3arc', self.objectHandle, x0, y0, theta0, kappa0, x1, y1, theta1, kappa1);
    end

    function iter = build_G2_2arc(self, x0, y0, theta0, kappa0, x1, y1, theta1, kappa1)
      % iter = list.build_G2_2arc(x0, y0, theta0, kappa0, x1, y1, theta1, kappa1) joins the two states with two
      % clothoids.
      iter = ClothoidListMexWrapper('build_G2_2arc', self.objectHandle, x0, y0, theta0, kappa0, x1, y1, theta1, kappa1);
    end

    function iter = build_G2_CLC(self, x0, y0, theta0, kappa0, x1, y1, theta1, kappa1)
      % iter = list.build_G2_CLC(x0, y0, theta0, kappa0, x1, y1, theta1, kappa1) joins the two states with
      % clothoid, line segment, clothoid; the end curvatures must not be zero.
      iter = ClothoidListMexWrapper('build_G2_CLC', self.objectHandle, x0, y0, theta0, kappa0, x1, y1, theta1, kappa1);
    end

    function iter = build_G2_3arc_fixed_length(self, L0, x0, y0, theta0, kappa0, L1, x1, y1, theta1, kappa1)
      % iter = list.build_G2_3arc_fixed_length(L0, x0, y0, theta0, kappa0, L1, x1, y1, theta1, kappa1) is
      % build_G2_3arc with the lengths L0 and L1 of the first and of the last clothoid fixed.
      iter = ClothoidListMexWrapper('build_G2_3arc_fixed_length', self.objectHandle, ...
                                    L0, x0, y0, theta0, kappa0, L1, x1, y1, theta1, kappa1);
    end

    % -- Segments ------------------------------------------------------------------------------------------------------

    function n = num_segments(self)
      % n = list.num_segments() is the number of clothoids.
      n = ClothoidListMexWrapper('num_segments', self.objectHandle);
    end

    function varargout = get(self, i)
      % C = list.get(i) is a copy of the i-th clothoid as a ClothoidCurve.
      % [x0, y0, theta0, kappa0, dkappa, L] = list.get(i) are its parameters.
      if nargout <= 1
        pars = num2cell(ClothoidListMexWrapper('get', self.objectHandle, i));
        varargout{1} = ClothoidCurve(pars{:});
      else
        varargout = cell(1, nargout);
        [varargout{:}] = ClothoidListMexWrapper('get', self.objectHandle, i);
      end
    end

    function P = segments(self)
      % P = list.segments() is a num_segments x 6 matrix, one row [x0 y0 theta0 kappa0 dkappa L] per clothoid.
      P = ClothoidListMexWrapper('segments', self.objectHandle);
    end

    function s = abscissae(self)
      % s = list.abscissae() are the abscissae of the breakpoints: the start of each clothoid, then the length.
      s = ClothoidListMexWrapper('abscissae', self.objectHandle);
    end

    function i = find_segment(self, s)
      % i = list.find_segment(s) is the index of the clothoid containing each abscissa s.
      i = ClothoidListMexWrapper('find_segment', self.objectHandle, s);
    end

    % -- Closest point in a range --------------------------------------------------------------------------------------

    function varargout = closest_point_in_range(self, qx, qy, first, last, varargin)
      % [x, y, s, t, iflag, dst, segment] = list.closest_point_in_range(qx, qy, first, last) is closest_point on the
      % clothoids first, ..., last (1-based); on a closed list first > last wraps around the end of the list.
      % list.closest_point_in_range(qx, qy, first, last, offset [, 'ISO' or 'SAE']) on the offset curve.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = ClothoidListMexWrapper('closest_point_in_range', self.objectHandle, qx, qy, first, last, ...
                                              varargin{:});
    end

    function varargout = closest_point_in_s_range(self, qx, qy, s_begin, s_end, varargin)
      % [x, y, s, t, iflag, dst, segment] = list.closest_point_in_s_range(qx, qy, s_begin, s_end) is closest_point
      % with the abscissa in [s_begin, s_end]; on a closed list the range goes forward from s_begin to s_end, wrapping
      % at the end of the list.
      % list.closest_point_in_s_range(qx, qy, s_begin, s_end, offset [, 'ISO' or 'SAE']) on the offset curve.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = ClothoidListMexWrapper('closest_point_in_s_range', self.objectHandle, qx, qy, s_begin, ...
                                              s_end, varargin{:});
    end

    % -- Closure -------------------------------------------------------------------------------------------------------

    function make_closed(self)
      % list.make_closed() marks the list as closed: the evaluation wraps the abscissa to [0, L).
      ClothoidListMexWrapper('make_closed', self.objectHandle);
    end

    function make_open(self)
      % list.make_open() marks the list as open.
      ClothoidListMexWrapper('make_open', self.objectHandle);
    end

    function closed = is_closed(self)
      % closed = list.is_closed() is true when the list is closed.
      closed = ClothoidListMexWrapper('is_closed', self.objectHandle);
    end

    % -- Files ---------------------------------------------------------------------------------------------------------

    function save(self, filename)
      % list.save(filename) writes the list in the format of the original toolbox: for each segment, a line
      % x y theta kappa at its start and one at its end.
      ClothoidListMexWrapper('save', self.objectHandle, char(filename));
    end

    function load(self, filename, varargin)
      % list.load(filename) reads a list written by save or by the original toolbox; each segment is rebuilt by G1
      % from its ends. list.load(filename, tol) sets the largest error allowed on the curvatures of the file (|kappa -
      % kappa_file| times the length, default 1e-8). On error the list is unchanged.
      ClothoidListMexWrapper('load', self.objectHandle, char(filename), varargin{:});
    end

    function export_table(self, filename)
      % list.export_table(filename) writes the parameters x y theta0 kappa0 dkappa L of each segment, one per line,
      % after a header line; import_table reads them back exactly.
      ClothoidListMexWrapper('export_table', self.objectHandle, char(filename));
    end

    function import_table(self, filename)
      % list.import_table(filename) reads a table written by export_table. On error the list is unchanged.
      ClothoidListMexWrapper('import_table', self.objectHandle, char(filename));
    end

    % -- Serialization -------------------------------------------------------------------------------------------------

    function s = saveobj(self)
      s.segments = self.segments();
      s.closed = self.is_closed();
    end
  end

  % -- Static methods: spline angles, serialization --------------------------------------------------------------------

  methods (Static)
    function [theta, iter] = spline_angles_G2(x, y, theta0, theta1, guess)
      % [theta, iter] = ClothoidList.spline_angles_G2(x, y, theta0, theta1) are the angles at the points of the G2
      % spline with end angles theta0 and theta1 (see build_G2), and the number of Newton steps. With guess (one angle
      % per point, e.g. the solution for nearby points) the Newton method starts from it (warm start).
      if nargin > 4
        [theta, iter] = ClothoidListMexWrapper('spline_angles_G2', x, y, theta0, theta1, guess);
      else
        [theta, iter] = ClothoidListMexWrapper('spline_angles_G2', x, y, theta0, theta1);
      end
    end

    function [theta, iter] = spline_angles_G2_cyclic(x, y, guess)
      % [theta, iter] = ClothoidList.spline_angles_G2_cyclic(x, y) are the angles of the periodic G2 spline; guess is
      % an optional warm start, as in spline_angles_G2.
      if nargin > 2
        [theta, iter] = ClothoidListMexWrapper('spline_angles_G2_cyclic', x, y, guess);
      else
        [theta, iter] = ClothoidListMexWrapper('spline_angles_G2_cyclic', x, y);
      end
    end

    function [theta, iter] = spline_angles_G2_optimal(x, y, target, guess)
      % [theta, iter] = ClothoidList.spline_angles_G2_optimal(x, y, target) are the angles of the G2 spline that
      % minimizes target (see build_G2_optimal); guess is an optional warm start, as in spline_angles_G2.
      if nargin > 3
        [theta, iter] = ClothoidListMexWrapper('spline_angles_G2_optimal', x, y, char(target), guess);
      else
        [theta, iter] = ClothoidListMexWrapper('spline_angles_G2_optimal', x, y, char(target));
      end
    end

    function [dx, dy, dtheta] = spline_adjoint_G2(x, y, theta, G)
      % [dx, dy, dtheta] = ClothoidList.spline_adjoint_G2(x, y, theta, G) is the gradient of a functional J of the G2
      % spline with angles theta (from spline_angles_G2) with respect to the points, the interior angles following the
      % points. G is (n - 1) x 4: row j holds the derivatives of J with respect to the length, kappa0, dkappa and the
      % final curvature of segment j. dtheta = [dJ/dtheta0, dJ/dtheta1] at fixed points.
      [dx, dy, dtheta] = ClothoidListMexWrapper('spline_adjoint_G2', x, y, theta, G);
    end

    function [dx, dy] = spline_adjoint_G2_cyclic(x, y, theta, G)
      % [dx, dy] = ClothoidList.spline_adjoint_G2_cyclic(x, y, theta, G) is spline_adjoint_G2 for the closed spline
      % with angles theta from spline_angles_G2_cyclic; all the angles follow the points. The first and the last point
      % are one point: dx(1) = dx(end) is the derivative when it moves with both its copies (likewise dy).
      [dx, dy] = ClothoidListMexWrapper('spline_adjoint_G2_cyclic', x, y, theta, G);
    end

    function theta = guess_spline_angles(x, y)
      % theta = ClothoidList.guess_spline_angles(x, y) is the initial guess of the angles used by the spline
      % solvers.
      theta = ClothoidListMexWrapper('guess_spline_angles', x, y);
    end

    % -- Serialization -------------------------------------------------------------------------------------------------

    function self = loadobj(s)
      self = ClothoidList();
      self.reserve(size(s.segments, 1));
      for i = 1:size(s.segments, 1)
        pars = num2cell(s.segments(i, :));
        self.push_back(pars{:});
      end
      if s.closed
        self.make_closed();
      end
    end
  end
end
