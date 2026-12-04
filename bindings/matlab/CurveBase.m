classdef (Abstract) CurveBase < matlab.mixin.Copyable
  % CurveBase  Methods shared by ClothoidCurve and ClothoidList.
  %
  % A curve is a handle to a C++ object owned by the MEX file of its class: B = A refers to the same curve,
  % B = A.copy() makes an independent one. The C++ object is released with the MATLAB object. save and load (and
  % parfor) store the parameters of the curve and build a new C++ object.
  %
  % The abscissae s and the offsets may be arrays: s and offset have the same size or one of them is a scalar, and
  % the results have the size of the larger one. A positive offset is on the left of the curve (ISO convention);
  % closest_point and distance also take the SAE convention (positive on the right).
  %
  % Errors have the identifier clothoids:argument (wrong call), clothoids:invalid_input (data that break a
  % precondition, e.g. an empty list) or clothoids:<status> (failure of the library, e.g. clothoids:not_converged).

  properties (SetAccess = private, Hidden = true)
    mexName % MEX file of the class
  end

  properties (SetAccess = protected, Hidden = true, Transient = true)
    objectHandle = uint64(0) % handle of the C++ object, valid only in this MATLAB session
  end

  methods (Access = protected)
    function obj = copyElement(self)
      obj = copyElement@matlab.mixin.Copyable(self);
      obj.objectHandle = uint64(0); % if the copy fails, obj must not delete the object of self
      obj.objectHandle = feval(self.mexName, 'copy', self.objectHandle);
    end
  end

  methods
    function self = CurveBase(mexName)
      self.mexName = mexName;
    end

    function delete(self)
      % Releases the C++ object.
      if self.objectHandle ~= 0
        feval(self.mexName, 'delete', self.objectHandle);
        self.objectHandle = uint64(0);
      end
    end

    % -- Initial and final state ---------------------------------------------------------------------------------------

    function L = length(self, varargin)
      % L = obj.length() is the length of the curve.
      % L = obj.length(offset [, 'ISO' or 'SAE']) is the length of the offset curve: the integral of
      % |1 - offset kappa(s)|, the two sides of a cusp added.
      L = feval(self.mexName, 'length', self.objectHandle, varargin{:});
    end

    function x = x_begin(self)
      x = feval(self.mexName, 'x_begin', self.objectHandle);
    end

    function y = y_begin(self)
      y = feval(self.mexName, 'y_begin', self.objectHandle);
    end

    function theta = theta_begin(self)
      theta = feval(self.mexName, 'theta_begin', self.objectHandle);
    end

    function kappa = kappa_begin(self)
      kappa = feval(self.mexName, 'kappa_begin', self.objectHandle);
    end

    function x = x_end(self)
      x = feval(self.mexName, 'x_end', self.objectHandle);
    end

    function y = y_end(self)
      y = feval(self.mexName, 'y_end', self.objectHandle);
    end

    function theta = theta_end(self)
      theta = feval(self.mexName, 'theta_end', self.objectHandle);
    end

    function kappa = kappa_end(self)
      kappa = feval(self.mexName, 'kappa_end', self.objectHandle);
    end

    % -- Evaluation ----------------------------------------------------------------------------------------------------

    function varargout = eval(self, varargin)
      % [x, y] = obj.eval(s) are the points at the abscissae s.
      % [x, y] = obj.eval(s, offset) are the points of the offset curve.
      % XY = obj.eval(...) returns them as a 2 x numel(s) matrix.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = feval(self.mexName, 'eval', self.objectHandle, varargin{:});
    end

    function varargout = eval_D(self, varargin)
      % [dx, dy] = obj.eval_D(s [, offset]) is the first derivative of the position, as eval.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = feval(self.mexName, 'eval_D', self.objectHandle, varargin{:});
    end

    function varargout = eval_DD(self, varargin)
      % [ddx, ddy] = obj.eval_DD(s [, offset]) is the second derivative of the position, as eval.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = feval(self.mexName, 'eval_DD', self.objectHandle, varargin{:});
    end

    function varargout = eval_DDD(self, varargin)
      % [dddx, dddy] = obj.eval_DDD(s [, offset]) is the third derivative of the position, as eval.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = feval(self.mexName, 'eval_DDD', self.objectHandle, varargin{:});
    end

    function varargout = evaluate(self, varargin)
      % [x, y, theta, kappa] = obj.evaluate(s) are the points, the angles and the curvatures at the abscissae s.
      % [x, y, theta, kappa] = obj.evaluate(s, offset) are the points, the angles and the curvatures of the offset
      % curve: theta is the angle of the curve, kappa = k / (1 - offset k), where k is the curvature of the curve, and
      % it is infinite at a cusp.
      % XYTK = obj.evaluate(...) returns them as a 4 x numel(s) matrix.
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = feval(self.mexName, 'evaluate', self.objectHandle, varargin{:});
    end

    function theta = theta(self, s)
      % theta = obj.theta(s) is the tangent angle at the abscissae s.
      theta = feval(self.mexName, 'theta', self.objectHandle, s);
    end

    function dtheta = theta_D(self, s)
      % dtheta = obj.theta_D(s) is the derivative of the angle, the curvature.
      dtheta = feval(self.mexName, 'theta_D', self.objectHandle, s);
    end

    function ddtheta = theta_DD(self, s)
      % ddtheta = obj.theta_DD(s) is the second derivative of the angle, the derivative of the curvature.
      ddtheta = feval(self.mexName, 'theta_DD', self.objectHandle, s);
    end

    function kappa = kappa(self, s)
      % kappa = obj.kappa(s) is the curvature at the abscissae s.
      kappa = feval(self.mexName, 'kappa', self.objectHandle, s);
    end

    function dkappa = kappa_D(self, s)
      % dkappa = obj.kappa_D(s) is the derivative of the curvature at the abscissae s.
      dkappa = feval(self.mexName, 'kappa_D', self.objectHandle, s);
    end

    % -- Closest point -------------------------------------------------------------------------------------------------

    function varargout = closest_point(self, qx, qy, varargin)
      % [x, y, s, t, iflag, dst] = obj.closest_point(qx, qy) is the point (x, y) of the curve closest to each query
      % point (qx, qy): s is its abscissa, t the signed distance of the query point along the left normal (when the
      % projection is orthogonal the query point is obj.eval(s, t)), dst the distance and iflag 1 when the
      % projection is orthogonal, -1 when the closest point is an end of the curve or a cusp of the offset curve and
      % the query point is not on the normal there. A ClothoidList also returns the index of the segment as 7th output.
      % obj.closest_point(qx, qy, offset) is the closest point of the offset curve, positive on the left, and t the
      % signed distance from it.
      % obj.closest_point(qx, qy, offset, 'SAE') uses the SAE convention: positive offsets and t on the right;
      % 'ISO' is the default.
      % P = obj.closest_point(...) returns them as a 6 x numel(qx) matrix (7 x numel(qx) for a ClothoidList).
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = feval(self.mexName, 'closest_point', self.objectHandle, qx, qy, varargin{:});
    end

    function dst = distance(self, qx, qy, varargin)
      % dst = obj.distance(qx, qy [, offset [, 'ISO' or 'SAE']]) is the distance of the query points from the curve,
      % or from its offset curve, see closest_point.
      dst = feval(self.mexName, 'distance', self.objectHandle, qx, qy, varargin{:});
    end

    % -- Intersections -------------------------------------------------------------------------------------------------

    function varargout = intersect(self, other, varargin)
      % [s1, s2] = obj.intersect(other) are the abscissae of the points common to obj and to other (a ClothoidCurve
      % or a ClothoidList), as column vectors sorted by s1.
      % obj.intersect(other, offset, other_offset) intersects the offset curves, positive on the left;
      % obj.intersect(other, offset, other_offset, 'SAE') with the offsets positive on the right.
      % [s1, s2, overlap, s1_end, s2_end] = obj.intersect(...) also tells the stretches shared by the two curves:
      % where overlap is true the curves coincide from (s1, s2) to (s1_end, s2_end); elsewhere s1_end = s1 and
      % s2_end = s2.
      [P, closed] = CurveBase.segments_of(other);
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = feval(self.mexName, 'intersect', self.objectHandle, P, closed, varargin{:});
    end

    function ok = collision(self, other, varargin)
      % ok = obj.collision(other [, offset, other_offset [, 'ISO' or 'SAE']]) is true when obj and other, or their
      % offset curves, have a point in common (see intersect); it stops at the first one.
      [P, closed] = CurveBase.segments_of(other);
      ok = feval(self.mexName, 'collision', self.objectHandle, P, closed, varargin{:});
    end

    function varargout = bounding_box(self, varargin)
      % [x_min, y_min, x_max, y_max] = obj.bounding_box() is the smallest axis-aligned box containing the curve.
      % obj.bounding_box(offset [, 'ISO' or 'SAE']) is the box of the offset curve.
      % B = obj.bounding_box(...) returns it as the row [x_min y_min x_max y_max].
      varargout = cell(1, max(nargout, 1));
      [varargout{:}] = feval(self.mexName, 'bounding_box', self.objectHandle, varargin{:});
    end

    function s = sample(self, max_angle, max_length, varargin)
      % s = obj.sample(max_angle, max_length) are abscissae for drawing the curve as a polyline, increasing from 0 to
      % the length: between two of them the tangent turns by at most max_angle and the curve is at most max_length
      % long (either can be Inf). The inflection points and the breakpoints of a list are among them.
      % obj.sample(max_angle, max_length, offset [, 'ISO' or 'SAE']) samples the offset curve, its cusps included.
      s = feval(self.mexName, 'sample', self.objectHandle, max_angle, max_length, varargin{:});
    end

    % -- Transformations -----------------------------------------------------------------------------------------------

    function translate(self, dx, dy)
      % obj.translate(dx, dy) moves the curve by (dx, dy).
      feval(self.mexName, 'translate', self.objectHandle, dx, dy);
    end

    function rotate(self, angle, cx, cy)
      % obj.rotate(angle, cx, cy) rotates the curve counterclockwise by angle around (cx, cy).
      feval(self.mexName, 'rotate', self.objectHandle, angle, cx, cy);
    end

    function scale(self, factor)
      % obj.scale(factor) scales the curve around its initial point; factor > 0.
      feval(self.mexName, 'scale', self.objectHandle, factor);
    end

    function reverse(self)
      % obj.reverse() traverses the curve in the opposite direction.
      feval(self.mexName, 'reverse', self.objectHandle);
    end

    % -- Plot ----------------------------------------------------------------------------------------------------------

    function h = plot(self, npts, varargin)
      % obj.plot() draws the curve with 400 points.
      % obj.plot(npts, ...) draws it with npts points, passing the other arguments to plot.
      if nargin < 2 || isempty(npts)
        npts = 400;
      end
      [x, y] = self.eval(linspace(0, self.length(), npts));
      hh = plot(x, y, varargin{:});
      if nargout > 0
        h = hh;
      end
    end
  end

  methods (Static, Access = protected)
    function [P, closed] = segments_of(curve)
      % The segments of a curve, one row [x0 y0 theta0 kappa0 dkappa L] each, and whether it is closed.
      if isa(curve, 'ClothoidList')
        P = curve.segments();
        closed = curve.is_closed();
      elseif isa(curve, 'ClothoidCurve')
        P = curve.get_pars();
        closed = false;
      else
        error('clothoids:argument', 'the other curve must be a ClothoidCurve or a ClothoidList');
      end
    end

    function c = vec(v, n, name, what)
      % The n elements of the vector v as a cell of scalars, for the MEX commands; what describes them.
      if ~isnumeric(v) || numel(v) ~= n
        error('clothoids:argument', '%s must be %s', name, what);
      end
      c = num2cell(double(v(:)'));
    end

    function c = pose(v, name)
      % A pose [x y theta] as a cell of three scalars.
      c = CurveBase.vec(v, 3, name, 'a pose [x y theta]');
    end

    function c = point(v, name)
      % A point [x y] as a cell of two scalars.
      c = CurveBase.vec(v, 2, name, 'a point [x y]');
    end

    function c = state(v, name)
      % A curve state [x y theta kappa] as a cell of four scalars.
      c = CurveBase.vec(v, 4, name, 'a state [x y theta kappa]');
    end
  end
end
