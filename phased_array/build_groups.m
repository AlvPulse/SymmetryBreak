function [gpps_vals, num_groups] = build_groups(M, sb_beams)
    num_beams_per_sb = length(sb_beams);
    num_groups = ceil(M / num_beams_per_sb);
    gpps_vals = (0:num_groups-1) * (360 / M);
end
