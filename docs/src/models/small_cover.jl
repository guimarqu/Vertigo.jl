# Machines that hold two units each, and at most one unit of overtime, must cover
# three units of work.
function small_cover_model()
    model = Model()
    @variable(model, x[k in 1:3], Bin)      # machine k is open
    @variable(model, 0 <= overtime <= 1)
    @constraint(model, cover, 2 * sum(x) + overtime >= 3)
    @objective(model, Min, 3 * x[1] + 4 * x[2] + 4.5 * x[3] + 5 * overtime)
    return model
end
