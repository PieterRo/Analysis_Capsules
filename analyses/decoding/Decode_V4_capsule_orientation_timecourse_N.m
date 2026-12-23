function OUT = Decode_V4_capsule_orientation_timecourse_N(varargin)
%DECODE_V4_CAPSULE_ORIENTATION_TIMECOURSE_N Decode V4 capsule axes over time.

OUT = Decode_V1_capsule_orientation_timecourse_N( ...
    'Area', 'V4', varargin{:});
end
