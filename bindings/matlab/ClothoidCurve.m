classdef ClothoidCurve < CurveBase
  % ClothoidCurve  A clothoid arc, parametrized by arc length s in [0, L]:
  %
  %   theta(s) = theta0 + kappa0 s + dkappa s^2 / 2,   kappa(s) = kappa0 + dkappa s
  %
  % C = ClothoidCurve() is a degenerate arc of zero length at the origin.
  % C = ClothoidCurve(start, dkappa, L) is the arc from the state start = [x0 y0 theta0 kappa0] with the curvature
  % derivative dkappa and the length L.
  %
  % C.build_G1(p0, p1) fits the arc between two poses [x y theta];
  % C.build_segment, C.build_arc_G1 and C.build_arc_3P make it a segment or a circle arc. The methods
  % shared with ClothoidList (eval, theta, kappa, translate, ...) are documented in CurveBase.

  methods
    function self = ClothoidCurve(varargin)
      self@CurveBase('ClothoidCurveMexWrapper');
      if nargin == 3
        start = CurveBase.state(varargin{1}, 'start');
        varargin = [start, varargin(2:3)];
      elseif nargin ~= 0
        error('clothoids:argument', 'ClothoidCurve() or ClothoidCurve(start, dkappa, L)');
      end
      self.objectHandle = ClothoidCurveMexWrapper('new', varargin{:});
    end

    % -- Construction --------------------------------------------------------------------------------------------------

    function build(self, start, dkappa, L)
      % C.build(start, dkappa, L) sets the arc from the state start = [x0 y0 theta0 kappa0] with the curvature
      % derivative dkappa and the length L.
      a = CurveBase.state(start, 'start');
      ClothoidCurveMexWrapper('build', self.objectHandle, a{:}, dkappa, L);
    end

    function iter = build_G1(self, p0, p1)
      % iter = C.build_G1(p0, p1) fits the arc from the pose p0 = [x0 y0 theta0] to the pose p1 = [x1 y1 theta1];
      % iter is the number of Newton steps. On error the arc is unchanged.
      a = [CurveBase.pose(p0, 'p0'), CurveBase.pose(p1, 'p1')];
      iter = ClothoidCurveMexWrapper('build_G1', self.objectHandle, a{:});
    end

    function [iter, D, DP] = build_G1_D(self, p0, p1)
      % [iter, D, DP] = C.build_G1_D(p0, p1) is build_G1 with the derivatives of the arc with
      % respect to the end angles and the end points. The rows of D (4 x 2) and DP (4 x 4) are the length, kappa0,
      % dkappa and the final curvature; the columns of D are d/dtheta0 and d/dtheta1, those of DP d/dx0, d/dy0, d/dx1
      % and d/dy1, at fixed end angles.
      a = [CurveBase.pose(p0, 'p0'), CurveBase.pose(p1, 'p1')];
      [iter, D, DP] = ClothoidCurveMexWrapper('build_G1_D', self.objectHandle, a{:});
    end

    function [iter, D, DD] = build_G1_DD(self, p0, p1)
      % [iter, D, DD] = C.build_G1_DD(p0, p1) is build_G1 with the derivatives of the arc with
      % respect to the end angles. The rows of D (4 x 2) and DD (4 x 3) are the length, kappa0, dkappa and the final
      % curvature; the columns of D are d/dtheta0 and d/dtheta1, those of DD d2/dtheta0^2, d2/dtheta0 dtheta1 and
      % d2/dtheta1^2.
      a = [CurveBase.pose(p0, 'p0'), CurveBase.pose(p1, 'p1')];
      [iter, D, DD] = ClothoidCurveMexWrapper('build_G1_DD', self.objectHandle, a{:});
    end

    function build_segment(self, p0, p1)
      % C.build_segment(p0, p1) makes C the segment from the point p0 = [x0 y0] to the point p1 = [x1 y1].
      a = [CurveBase.point(p0, 'p0'), CurveBase.point(p1, 'p1')];
      ClothoidCurveMexWrapper('build_segment', self.objectHandle, a{:});
    end

    function build_arc_G1(self, p0, p1)
      % C.build_arc_G1(p0, p1) makes C the circle arc from the pose p0 = [x0 y0 theta0] to the point p1 = [x1 y1]. It
      % turns by twice the angle from theta0 to the chord, taken in [-pi, pi].
      a = [CurveBase.pose(p0, 'p0'), CurveBase.point(p1, 'p1')];
      ClothoidCurveMexWrapper('build_arc_G1', self.objectHandle, a{:});
    end

    function build_arc_3P(self, p0, p1, p2)
      % C.build_arc_3P(p0, p1, p2) makes C the circle arc from the point p0 through p1 to p2, each [x y].
      a = [CurveBase.point(p0, 'p0'), CurveBase.point(p1, 'p1'), CurveBase.point(p2, 'p2')];
      ClothoidCurveMexWrapper('build_arc_3P', self.objectHandle, a{:});
    end

    % -- Parameters ----------------------------------------------------------------------------------------------------

    function varargout = get_pars(self)
      % [x0, y0, theta0, kappa0, dkappa, L] = C.get_pars() are the parameters of the arc.
      % P = C.get_pars() returns them as the row [x0 y0 theta0 kappa0 dkappa L].
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = ClothoidCurveMexWrapper('get_pars', self.objectHandle);
    end

    function dk = dkappa(self)
      % dk = C.dkappa() is the derivative of the curvature, constant along the arc.
      dk = ClothoidCurveMexWrapper('dkappa', self.objectHandle);
    end

    % -- Integral quantities -------------------------------------------------------------------------------------------

    function v = integral_curvature2(self)
      % v = C.integral_curvature2() is the integral of kappa(s)^2 on [0, L].
      v = ClothoidCurveMexWrapper('integral_curvature2', self.objectHandle);
    end

    function v = integral_jerk2(self)
      % v = C.integral_jerk2() is the integral of kappa'(s)^2 + kappa(s)^4 on [0, L].
      v = ClothoidCurveMexWrapper('integral_jerk2', self.objectHandle);
    end

    function v = integral_snap2(self)
      % v = C.integral_snap2() is the integral of kappa(s)^6 + 9 kappa(s)^2 kappa'(s)^2 on [0, L].
      v = ClothoidCurveMexWrapper('integral_snap2', self.objectHandle);
    end

    function v = theta_total_variation(self)
      % v = C.theta_total_variation() is the integral of |kappa(s)| on [0, L].
      v = ClothoidCurveMexWrapper('theta_total_variation', self.objectHandle);
    end

    function v = kappa_total_variation(self)
      % v = C.kappa_total_variation() is the integral of |kappa'(s)| on [0, L].
      v = ClothoidCurveMexWrapper('kappa_total_variation', self.objectHandle);
    end

    function varargout = theta_range(self)
      % [theta_min, theta_max] = C.theta_range() is the range of the angle on [0, L], also as a row [min max].
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = ClothoidCurveMexWrapper('theta_range', self.objectHandle);
    end

    function varargout = kappa_range(self)
      % [kappa_min, kappa_max] = C.kappa_range() is the range of the curvature on [0, L], also as a row [min max].
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = ClothoidCurveMexWrapper('kappa_range', self.objectHandle);
    end

    % -- Transformations -----------------------------------------------------------------------------------------------

    function change_origin(self, x0, y0)
      % C.change_origin(x0, y0) moves the initial point to (x0, y0), keeping the shape of the arc.
      ClothoidCurveMexWrapper('change_origin', self.objectHandle, x0, y0);
    end

    function trim(self, s_begin, s_end)
      % C.trim(s_begin, s_end) keeps the part of the arc between the two abscissae.
      ClothoidCurveMexWrapper('trim', self.objectHandle, s_begin, s_end);
    end

    function change_curvilinear_origin(self, s0, L)
      % C.change_curvilinear_origin(s0, L) starts the arc at the abscissa s0 (any real value: the arc is extended)
      % and sets its length to L.
      ClothoidCurveMexWrapper('change_curvilinear_origin', self.objectHandle, s0, L);
    end

    % -- Serialization -------------------------------------------------------------------------------------------------

    function s = saveobj(self)
      s.pars = self.get_pars();
    end
  end

  methods (Static)
    function self = loadobj(s)
      self = ClothoidCurve(s.pars(1:4), s.pars(5), s.pars(6));
    end
  end
end
