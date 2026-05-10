function is_eq = check_relaxed_equality(p1, p2, epsilon)
    diff = abs(mod(p1 - p2 + 180, 360) - 180);
    is_eq = diff <= epsilon;
end
