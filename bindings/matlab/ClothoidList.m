classdef ClothoidList < CurveBase
  % ClothoidList  A sequence of clothoids parametrized by the cumulated arc length.
  %
  % list = ClothoidList() is an empty list; the builders replace its content:
  %   list.build_G1(x, y [, theta])           G1 clothoids through the points
  %   list.build_biarc_G1(x, y [, theta])     biarcs (pairs of circle arcs) through the points
  %   list.build_polyline(x, y)               the polyline through the points; build_polyline(other, tol)
  %                                           approximates a list or a curve
  %   list.build_biarc(p0, p1) and build_biarc_3P(p0, p1, p2): one biarc
  %   list.build_dubins(start, goal, k_max)   the Dubins path between two poses [x y theta]
  %   list.build_dubins_3p(start, middle, goal, k_max) the Dubins path through a point [x y]
  %   list.build_dubins_route(x, y, theta0, theta1, k_max) Dubins paths through the points
  %   list.build_reeds_shepp(start, goal, k_max) the Reeds-Shepp path (forward and backward)
  %   list.build_G2(x, y, theta0, theta1)     G2 spline with assigned end angles (and curvatures, see build_G2)
  %   list.build_G2_cyclic(x, y)              periodic G2 spline
  %   list.build_G2_optimal(x, y, target)     G2 spline minimizing a functional
  %   list.build_G2_3clothoids(p0, p1) and the other G2 Hermite builders, between states [x y theta kappa]
  %
  % A point is a vector [x y], a pose [x y theta] (a point with the angle of the tangent, or the heading of a vehicle),
  % a state [x y theta kappa].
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
      % list.push_back(other) appends the segments of the ClothoidList other (or of list itself).
      % list.push_back(start, dkappa, L) appends the clothoid from the state start = [x0 y0 theta0 kappa0].
      % list.push_back(kappa0, dkappa, L) appends a clothoid starting at the end of the list (not empty).
      % It is not checked that the new segments start where the list ends.
      if nargin == 2 && isa(varargin{1}, 'ClothoidCurve')
        pars = num2cell(varargin{1}.get_pars());
        ClothoidListMexWrapper('push_back', self.objectHandle, pars{:});
      elseif nargin == 2 && isa(varargin{1}, 'ClothoidList')
        ClothoidListMexWrapper('push_back_list', self.objectHandle, varargin{1}.objectHandle);
      elseif nargin == 4 && numel(varargin{1}) == 4
        start = CurveBase.state(varargin{1}, 'start');
        ClothoidListMexWrapper('push_back', self.objectHandle, start{:}, varargin{2:3});
      else
        ClothoidListMexWrapper('push_back', self.objectHandle, varargin{:});
      end
    end

    function push_back_G1(self, varargin)
      % list.push_back_G1(p1) appends the G1 clothoid from the end of the list (not empty) to the pose
      % p1 = [x1 y1 theta1].
      % list.push_back_G1(p0, p1) appends the G1 clothoid from the pose p0 to the pose p1.
      a = ClothoidList.poses(varargin{:});
      ClothoidListMexWrapper('push_back_G1', self.objectHandle, a{:});
    end

    function push_back_segment(self, p1)
      % list.push_back_segment(p1) appends the segment from the end of the list (not empty) to the point p1 = [x1 y1].
      a = CurveBase.point(p1, 'p1');
      ClothoidListMexWrapper('push_back_segment', self.objectHandle, a{:});
    end

    function push_back_biarc(self, varargin)
      % list.push_back_biarc(p1) appends the biarc (two circle arcs) from the end of the list (not empty) to the pose
      % p1 = [x1 y1 theta1].
      % list.push_back_biarc(p0, p1) appends the biarc from the pose p0 to the pose p1.
      a = ClothoidList.poses(varargin{:});
      ClothoidListMexWrapper('push_back_biarc', self.objectHandle, a{:});
    end

    % -- Builders through points ---------------------------------------------------------------------------------------

    function build_G1(self, x, y, varargin)
      % list.build_G1(x, y, theta) joins the points (x(i), y(i)) with angles theta(i) by G1 clothoids.
      % list.build_G1(x, y) estimates the angles at the points with biarcs.
      ClothoidListMexWrapper('build_G1', self.objectHandle, x, y, varargin{:});
    end

    function build_polyline(self, a, b)
      % list.build_polyline(x, y) is the polyline through the points (x(i), y(i)): n - 1 segments.
      % list.build_polyline(other, tol) is a polyline with its vertices on the ClothoidList other (another list), and
      % list.build_polyline(C, tol) one on the ClothoidCurve C, within the distance tol of it.
      if isa(a, 'ClothoidList')
        ClothoidListMexWrapper('build_polyline_list', self.objectHandle, a.objectHandle, b);
      elseif isa(a, 'ClothoidCurve')
        pars = num2cell(a.get_pars());
        ClothoidListMexWrapper('build_polyline_curve', self.objectHandle, pars{:}, b);
      else
        ClothoidListMexWrapper('build_polyline', self.objectHandle, a, b);
      end
    end

    function build_biarc_G1(self, x, y, varargin)
      % list.build_biarc_G1(x, y, theta) joins the points (x(i), y(i)) with angles theta(i) by biarcs: 2 (n - 1)
      % circle arcs.
      % list.build_biarc_G1(x, y) takes at each point the mean of the directions of the chords from it, weighted by
      % the inverse of their lengths.
      ClothoidListMexWrapper('build_biarc_G1', self.objectHandle, x, y, varargin{:});
    end

    function build_G2(self, x, y, varargin)
      % list.build_G2(x, y, theta0, theta1) is the G2 spline through the points with the end angles theta0 and
      % theta1: one clothoid between consecutive points.
      % list.build_G2(x, y, [theta0 kappa0], [theta1 kappa1]) also assigns the end curvatures: the first and the last
      % clothoid are replaced by three-clothoid G2 transitions.
      if numel(varargin) == 2 && numel(varargin{1}) == 2
        a = [CurveBase.vec(varargin{1}, 2, 'the initial condition', '[theta0 kappa0]'), ...
             CurveBase.vec(varargin{2}, 2, 'the final condition', '[theta1 kappa1]')];
        ClothoidListMexWrapper('build_G2', self.objectHandle, x, y, a{:});
      else
        ClothoidListMexWrapper('build_G2', self.objectHandle, x, y, varargin{:});
      end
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

    % -- Builders from the data at the breakpoints ---------------------------------------------------------------------

    function build_from_curvature(self, start, s, kappa)
      % list.build_from_curvature(start, s, kappa) is the list from the pose start = [x0 y0 theta0] whose curvature
      % goes linearly from kappa(k) to kappa(k + 1) between the increasing abscissae s(k) and s(k + 1).
      a = CurveBase.pose(start, 'start');
      ClothoidListMexWrapper('build_from_curvature', self.objectHandle, a{:}, s, kappa);
    end

    function build_from_nodes(self, x, y, s, theta, kappa)
      % list.build_from_nodes(x, y, s, theta, kappa) is the list with segment k from the state x(k), y(k), theta(k),
      % kappa(k) at the abscissa s(k) to the abscissa s(k + 1), where its curvature reaches kappa(k + 1): the inverse
      % of get_XY and get_STK.
      ClothoidListMexWrapper('build_from_nodes', self.objectHandle, x, y, s, theta, kappa);
    end

    % -- G2 Hermite builders -------------------------------------------------------------------------------------------

    function build_biarc(self, p0, p1)
      % list.build_biarc(p0, p1) is the biarc from the pose p0 = [x0 y0 theta0] to the pose p1 = [x1 y1 theta1]: two
      % circle arcs with the same tangent where they meet.
      a = [CurveBase.pose(p0, 'p0'), CurveBase.pose(p1, 'p1')];
      ClothoidListMexWrapper('build_biarc', self.objectHandle, a{:});
    end

    function build_biarc_3P(self, p0, p1, p2)
      % list.build_biarc_3P(p0, p1, p2) is the biarc from the point p0 to the point p2 whose arcs meet at the point p1,
      % each [x y].
      a = [CurveBase.point(p0, 'p0'), CurveBase.point(p1, 'p1'), CurveBase.point(p2, 'p2')];
      ClothoidListMexWrapper('build_biarc_3P', self.objectHandle, a{:});
    end

    function [type, gradient] = build_dubins(self, start, goal, k_max)
      % [type, gradient] = list.build_dubins(start, goal, k_max) is the shortest path from the pose
      % start = [x0 y0 theta0] to the pose goal = [x1 y1 theta1] whose curvature is at most k_max in absolute value:
      % three circle arcs of curvature +-k_max or segments, some of length 0. type is its kind, 'LSL', 'RSR', 'LSR',
      % 'RSL', 'LRL' or 'RLR'; gradient the derivatives of its length with respect to theta0 and theta1.
      a = [CurveBase.pose(start, 'start'), CurveBase.pose(goal, 'goal')];
      [code, gradient] = ClothoidListMexWrapper('build_dubins', self.objectHandle, a{:}, k_max);
      names = {'LSL', 'RSR', 'LSR', 'RSL', 'LRL', 'RLR'};
      type = names{code + 1};
    end

    function [word, reverse] = build_reeds_shepp(self, start, goal, k_max, varargin)
      % [word, reverse] = list.build_reeds_shepp(start, goal, k_max) is the shortest path from the pose
      % start = [x0 y0 theta0] to the pose goal = [x1 y1 theta1] for a vehicle that turns with curvature at most k_max
      % and drives forward and backward (Reeds-Shepp): 3 to 5 circle arcs and segments, in the direction of travel.
      % word is the kind of each segment, e.g. 'LRSLR' ('L', 'R' as the vehicle steers), reverse is true for those
      % driven backward, where the heading is the angle of the segment plus pi (see reeds_shepp_pose).
      % list.build_reeds_shepp(..., method) with method 'accelerated' (the default) or 'exhaustive'.
      a = [CurveBase.pose(start, 'start'), CurveBase.pose(goal, 'goal')];
      [codes, back] = ClothoidListMexWrapper('build_reeds_shepp', self.objectHandle, a{:}, k_max, varargin{:});
      word = char(codes);
      reverse = logical(back);
    end

    function [word, reverse] = build_reeds_shepp_to_point(self, start, point, k_max)
      % [word, reverse] = list.build_reeds_shepp_to_point(start, point, k_max) is the shortest Reeds-Shepp path (see
      % build_reeds_shepp) from the pose start = [x0 y0 theta0] to the point [x1 y1], the final heading free: 2 or 3
      % segments in closed form. The final heading is the angle at the end of the list, plus pi when the last segment
      % is driven backward.
      a = [CurveBase.pose(start, 'start'), CurveBase.point(point, 'point')];
      [codes, back] = ClothoidListMexWrapper('build_reeds_shepp_to_point', self.objectHandle, a{:}, k_max);
      word = char(codes);
      reverse = logical(back);
    end

    function varargout = reeds_shepp_pose(self, reverse, s)
      % [x, y, heading, backward] = list.reeds_shepp_pose(reverse, s) is the vehicle after driving the distances s
      % along the Reeds-Shepp path in the list, with reverse from build_reeds_shepp or build_reeds_shepp_to_point:
      % the heading is the angle of the path, plus pi where the vehicle drives backward. At a change of direction the
      % vehicle is at the end of the segment it arrives on; s is clipped to the length of the path.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = ClothoidListMexWrapper('reeds_shepp_pose', self.objectHandle, double(reverse), s);
      if nargout > 3
        varargout{4} = logical(varargout{4});
      end
    end

    function [types, evaluations] = build_dubins_3p(self, start, middle, goal, k_max, varargin)
      % [types, evaluations] = list.build_dubins_3p(start, middle, goal, k_max) is the shortest path from the pose
      % start = [xi yi thetai] through the point middle = [xm ym] to the pose goal = [xf yf thetaf] whose curvature is
      % at most k_max: two Dubins paths, six segments, with the angle at the middle point searched. types is the cell
      % of their kinds, e.g. {'LSR', 'RSL'}; evaluations the number of pairs of paths computed.
      % list.build_dubins_3p(..., method) selects the search: 'sample', 'pattern_search', 'pattern_trichotomy',
      % 'pattern_search_bracket', 'pattern_trichotomy_bracket' (the default) or 'ellipse'.
      % list.build_dubins_3p(..., method, tol) also sets the width of the final bracket of the middle angle (default
      % 1e-8; the original toolbox uses one degree).
      a = [CurveBase.pose(start, 'start'), CurveBase.point(middle, 'middle'), CurveBase.pose(goal, 'goal')];
      [codes, evaluations] = ClothoidListMexWrapper('build_dubins_3p', self.objectHandle, a{:}, k_max, varargin{:});
      names = {'LSL', 'RSR', 'LSR', 'RSL', 'LRL', 'RLR'};
      types = names(codes + 1);
    end

    function build_dubins_route(self, x, y, theta0, theta1, k_max, varargin)
      % list.build_dubins_route(x, y, theta0, theta1, k_max) is a route of Dubins paths through the points (x(i), y(i))
      % with the angles theta0 at the first and theta1 at the last one: 3 (n - 1) segments. The angles at the inner
      % points come from a greedy search (build_dubins_3p from each point through the next one), not from the
      % shortest route. list.build_dubins_route(..., method) selects the search method of build_dubins_3p.
      ClothoidListMexWrapper('build_dubins_route', self.objectHandle, x, y, theta0, theta1, k_max, varargin{:});
    end

    function iter = build_G2_3clothoids(self, p0, p1)
      % iter = list.build_G2_3clothoids(p0, p1), with the states p0 = [x0 y0 theta0 kappa0] and p1 = [x1 y1 theta1 kappa1],
      % joins the two states (position, angle and curvature) with three clothoids; iter is the number of Newton steps.
      a = [CurveBase.state(p0, 'p0'), CurveBase.state(p1, 'p1')];
      iter = ClothoidListMexWrapper('build_G2_3clothoids', self.objectHandle, a{:});
    end

    function iter = build_G2_2clothoids(self, p0, p1)
      % iter = list.build_G2_2clothoids(p0, p1), with the states p0 = [x0 y0 theta0 kappa0] and p1 = [x1 y1 theta1 kappa1],
      % joins the two states with two clothoids.
      a = [CurveBase.state(p0, 'p0'), CurveBase.state(p1, 'p1')];
      iter = ClothoidListMexWrapper('build_G2_2clothoids', self.objectHandle, a{:});
    end

    function iter = build_G2_CLC(self, p0, p1)
      % iter = list.build_G2_CLC(p0, p1), with the states p0 = [x0 y0 theta0 kappa0] and p1 = [x1 y1 theta1 kappa1],
      % joins the two states with clothoid, line segment, clothoid; the end curvatures must not be zero.
      a = [CurveBase.state(p0, 'p0'), CurveBase.state(p1, 'p1')];
      iter = ClothoidListMexWrapper('build_G2_CLC', self.objectHandle, a{:});
    end

    function iter = build_G2_3clothoids_fixed_length(self, L0, p0, L1, p1)
      % iter = list.build_G2_3clothoids_fixed_length(L0, p0, L1, p1) is build_G2_3clothoids with the lengths L0 and L1
      % of the first and of the last clothoid fixed.
      a = CurveBase.state(p0, 'p0');
      b = CurveBase.state(p1, 'p1');
      iter = ClothoidListMexWrapper('build_G2_3clothoids_fixed_length', self.objectHandle, L0, a{:}, L1, b{:});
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
        pars = ClothoidListMexWrapper('get', self.objectHandle, i);
        varargout{1} = ClothoidCurve(pars(1:4), pars(5), pars(6));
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

    function [s, theta, kappa] = get_STK(self)
      % [s, theta, kappa] = list.get_STK() are the abscissae, the angles and the curvatures at the breakpoints: the
      % start of each clothoid, then the end of the list (rows of num_segments() + 1 values).
      P = self.segments();
      s = self.abscissae();
      theta = [P(:, 3).', self.theta_end()];
      kappa = [P(:, 4).', self.kappa_end()];
    end

    function [x, y] = get_XY(self)
      % [x, y] = list.get_XY() are the points at the breakpoints, as get_STK.
      P = self.segments();
      x = [P(:, 1).', self.x_end()];
      y = [P(:, 2).', self.y_end()];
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

    function varargout = joint_gaps(self)
      % [dx, dy, dtheta, dkappa] = list.joint_gaps() are the jumps at the joints, one per clothoid: the start of the
      % next clothoid minus the end of this one, the angle in [-pi, pi]; the last ones go from the end of the list to
      % its start (the gap that closes it). G = list.joint_gaps() returns them as a num_segments x 4 matrix.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = ClothoidListMexWrapper('joint_gaps', self.objectHandle);
    end

    function varargout = max_joint_gap(self)
      % [dx, dy, dtheta, dkappa] = list.max_joint_gap() are the largest absolute jumps at the joints between
      % consecutive clothoids, and where the list closes when it is closed: all zero for a G2 list. G =
      % list.max_joint_gap() returns them as a row.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = ClothoidListMexWrapper('max_joint_gap', self.objectHandle);
    end

    function varargout = closing_gap(self)
      % [dx, dy, dtheta, dkappa] = list.closing_gap() are the jumps from the end of the list (not empty) to its start.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = ClothoidListMexWrapper('closing_gap', self.objectHandle);
    end

    % -- Transformations -----------------------------------------------------------------------------------------------

    function change_origin(self, x0, y0)
      % list.change_origin(x0, y0) translates the list so that it starts at (x0, y0).
      ClothoidListMexWrapper('change_origin', self.objectHandle, x0, y0);
    end

    function trim(self, s_begin, s_end)
      % list.trim(s_begin, s_end) keeps the part of the list between the two abscissae, as an open list starting at
      % abscissa 0. On a closed list the part goes forward from s_begin to s_end, across the closing point; on an open
      % list s_begin <= s_end and the range is clipped to [0, L].
      ClothoidListMexWrapper('trim', self.objectHandle, s_begin, s_end);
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

  methods (Static, Access = private)
    function c = poses(varargin)
      % One or two poses [x y theta] as a cell of scalars.
      c = {};
      for i = 1:numel(varargin)
        c = [c, CurveBase.pose(varargin{i}, sprintf('p%d', i - 1 + (numel(varargin) == 1)))]; %#ok<AGROW>
      end
    end
  end

  methods (Static)
    function L = reeds_shepp_length(start, x1, y1, theta1, k_max, varargin)
      % L = ClothoidList.reeds_shepp_length(start, x1, y1, theta1, k_max [, method]) are the lengths of the
      % Reeds-Shepp paths (see build_reeds_shepp) from the pose start = [x0 y0 theta0] to the goals (x1, y1, theta1),
      % arrays of the same size.
      a = CurveBase.pose(start, 'start');
      L = ClothoidListMexWrapper('reeds_shepp_length', a{:}, x1, y1, theta1, k_max, varargin{:});
    end

    function L = reeds_shepp_length_to_point(start, x1, y1, k_max)
      % L = ClothoidList.reeds_shepp_length_to_point(start, x1, y1, k_max) are the lengths of the shortest
      % Reeds-Shepp paths from the pose start = [x0 y0 theta0] to the points (x1, y1), arrays of the same size, the
      % final heading free.
      a = CurveBase.pose(start, 'start');
      L = ClothoidListMexWrapper('reeds_shepp_length_to_point', a{:}, x1, y1, k_max);
    end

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
