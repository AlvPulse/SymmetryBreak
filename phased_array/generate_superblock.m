function sb_beams = generate_superblock(sb_type)
    if strcmp(sb_type, '1-bit')
        sb_beams = struct('pps', {0, 90, 180, 270}, 'seq', {[0, 0, 0, 0], [0, 90, 180, 270], [180, 0, 180, 0], [180, 90, 0, 270]});
    else
        error('Unsupported superblock type');
    end
end
