function validate_cost_weights(mpc)

if ~isempty(mpc.tracking_cost)
    if ~isempty(mpc.y_use_k0)
        validate_weight_pages(mpc.Qe_0,'Qe_0');
    end
    validate_weight_pages(mpc.Qe,'Qe');
    if ~isempty(mpc.y_use_ter)
        validate_weight_pages(mpc.Qe_ter,'Qe_ter');
    end
end

if ~isempty(mpc.quad_control_cost)
    validate_weight_pages(mpc.Ru,'Ru');
end

if ~isempty(mpc.controlrate_cost)
    validate_weight_pages(mpc.Rdu,'Rdu');
end

if ~isempty(mpc.quad_custom_cost)
    if ~isempty(mpc.z_use_k0)
        validate_weight_pages(mpc.Qz_0,'Qz_0');
    end
    validate_weight_pages(mpc.Qz,'Qz');
    if ~isempty(mpc.z_use_ter)
        validate_weight_pages(mpc.Qz_ter,'Qz_ter');
    end
end

if ~isempty(mpc.ter_ingredients)
    if isempty(mpc.P)
        error('CHRONOS:InvalidCostWeight','Active terminal weight P must be nonempty.');
    end
    validate_weight_page(mpc.P,'P',1,true);
end

end

function validate_weight_pages(weights,name)

if isempty(weights)
    return
end
for page = 1:size(weights,3)
    validate_weight_page(weights(:,:,page),name,page,false);
end

end

function validate_weight_page(weight,name,page,require_positive_definite)

if ~(isnumeric(weight) || islogical(weight)) || ~isreal(weight) || ...
        any(~isfinite(weight(:)))
    error('CHRONOS:InvalidCostWeight','Weight %s page %d must be real and finite.',name,page);
end

scale = max(abs(weight(:)));
scaled_weight = weight;
if scale ~= 0
    scaled_weight = weight ./ scale;
end
tolerance = size(weight,1) * eps(norm(scaled_weight,'fro'));
if norm(scaled_weight - scaled_weight.','fro') > tolerance
    error('CHRONOS:InvalidCostWeight','Weight %s page %d must be symmetric.',name,page);
end

if require_positive_definite
    symmetric_weight = weight + 0.5 .* (weight.' - weight);
    [~,failure] = chol(symmetric_weight);
    if failure ~= 0
        error('CHRONOS:InvalidCostWeight','Weight %s page %d must be positive definite.',name,page);
    end
else
    symmetric_weight = 0.5 .* (scaled_weight + scaled_weight.');
    if any(eig(full(symmetric_weight)) < -tolerance)
        error('CHRONOS:InvalidCostWeight', ...
            'Weight %s page %d must be positive semidefinite.',name,page);
    end
end

end
