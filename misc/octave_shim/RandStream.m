classdef RandStream < handle
  % Octave stand-in for MATLAB RandStream: seeds the global generators (rand/randn 'state').
  properties
    seed
  end
  methods
    function obj = RandStream(type, varargin)
      obj.seed = varargin{2};
      rand('state', obj.seed);  randn('state', obj.seed);
    end
    function r = randn(obj, varargin)
      r = builtin('randn', varargin{:});
    end
    function r = rand(obj, varargin)
      r = builtin('rand', varargin{:});
    end
    function r = randperm(obj, n, k)
      [~, i] = sort(builtin('rand', n, 1));  r = i(1:k)';
    end
  end
end
