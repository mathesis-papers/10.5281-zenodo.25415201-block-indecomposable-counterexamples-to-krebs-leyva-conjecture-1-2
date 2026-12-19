"""Finite certificates for the three families of relation matrices."""

from itertools import combinations


def unit(length, index):
    return tuple(int(position == index) for position in range(length))


def require(condition, description):
    if not condition:
        raise ValueError(description)


def group_normalize(vector, modulus):
    if modulus is None:
        return tuple(vector)
    return (vector[0] % modulus, *vector[1:])


def check_graph(columns, steps, colors, color_count, clique_size, torsion=None,
                distinct_steps=True):
    dimension = len(steps[0])
    zero = (0,) * dimension
    signed_steps = {
        group_normalize(tuple(sign * entry for entry in step), torsion)
        for step in steps for sign in (-1, 1)
    }
    require(zero not in signed_steps, "looplessness")
    if distinct_steps:
        require(len(signed_steps) == 2 * len(steps), "distinct signed steps")
    require(all(color % color_count for color in colors), "nonzero colors")
    for column in columns:
        image = tuple(sum(coefficient * step[coordinate]
                          for coefficient, step in zip(column, steps))
                      for coordinate in range(dimension))
        require(group_normalize(image, torsion) == zero, "quotient relation")
        require(sum(coefficient * color for coefficient, color in zip(column, colors))
                % color_count == 0, "color relation")
    clique = [group_normalize(tuple(multiplier * entry for entry in steps[0]), torsion)
              for multiplier in range(clique_size)]
    require(len(set(clique)) == clique_size, "distinct clique vertices")
    for left, right in combinations(clique, 2):
        difference = group_normalize(tuple(b - a for a, b in zip(left, right)), torsion)
        require(difference in signed_steps, "clique edge")


def check_rows(rows, coordinate_indices, coefficients, modulus=None):
    rank = len(rows[0])
    require(all(any(row) for row in rows), "nonzero rows")
    require(len(set(rows)) == len(rows), "distinct rows")
    coordinate_rows = [rows[index] for index in coordinate_indices]
    require(len(set(coordinate_rows)) == len(coordinate_rows), "distinct coordinate rows")
    require(all(sum(row) == 1 and all(value in (0, 1) for value in row)
                for row in coordinate_rows), "coordinate rows")
    combination = tuple(rows[0][index] + sum(coefficient * row[index]
                                                for coefficient, row in zip(coefficients, coordinate_rows))
                        for index in range(rank))
    if modulus is None:
        require(combination == (0,) * rank, "minimal dependence certificate")
        require(len(coordinate_rows) == rank and all(coefficients), "full support")
    else:
        require(all(value % modulus == 0 for value in combination), "modular dependence certificate")
        require(len(coordinate_rows) == rank - 1, "rank of coordinate rows")
        require(sum(value != 0 for value in combination) == 1 and
                sum(abs(value) for value in combination) == modulus, "nonzero determinant minor")
        require(all(coefficient % modulus for coefficient in coefficients), "full modular support")
        for subset in range(1, 1 << len(coordinate_rows)):
            restricted = [sum(coefficient * row[index] for position, (coefficient, row)
                              in enumerate(zip(coefficients, coordinate_rows)) if subset & (1 << position))
                          for index in range(rank)]
            require(any(value % modulus for value in restricted), "no vanishing restricted relation")


def torsion_family(rank, row_count):
    modulus = 2 * rank - 1
    tail = row_count - rank + 1
    first = tuple(range(-2, -rank, -1)) + (modulus, 1)
    rows = [first] + [unit(rank, index) for index in range(rank - 2)]
    rows += [tuple(index * value for value in unit(rank, rank - 1)) for index in range(1, tail + 1)]
    coordinates = list(range(1, rank))
    check_rows(rows, coordinates, list(range(2, rank)) + [-1], modulus)
    dimension = tail
    steps = [(index,) + (0,) * (dimension - 1) for index in range(1, rank)]
    steps += [tuple(-index for index in range(1, dimension + 1))] + [unit(dimension, index) for index in range(1, dimension)]
    target = (-1 - sum(range(3, tail + 1))) % modulus
    second_color = next(color for color in (1, 2) if (target - 2 * color) % modulus)
    colors = list(range(1, rank)) + [(target - 2 * second_color) % modulus, second_color] + [1] * (tail - 2)
    check_graph(list(zip(*rows)), steps, colors, modulus, modulus, modulus)


def free_family(rank, row_count, color_count):
    tail = row_count - rank
    coefficients = [index + (index - 1) // (color_count - 1) for index in range(1, rank + 1)]
    lower_bound = max(coefficients[-1], tail)
    coupling = next(value for value in range(lower_bound + 1, lower_bound + color_count + 1)
                    if (value + sum(range(1, tail + 1))) % color_count == 0)
    rows = [tuple(-value for value in coefficients[1:]) + (coupling,)]
    rows += [unit(rank, index) for index in range(rank - 1)]
    rows += [tuple(index * value for value in unit(rank, rank - 1)) for index in range(1, tail + 1)]
    check_rows(rows, list(range(1, rank + 1)), coefficients[1:] + [-coupling])
    steps = [(coefficient,) + (0,) * (tail - 1) for coefficient in coefficients]
    steps += [(-coupling,) + tuple(-index for index in range(2, tail + 1))] + [unit(tail, index) for index in range(1, tail)]
    colors = coefficients + [1] * tail
    check_graph(list(zip(*rows)), steps, colors, color_count, color_count)


def rank_three_family(parameter):
    tail = 4 * parameter
    rows = [(-2, -3, 4), (1, 0, 0), (0, 1, 0)]
    rows.extend((0, 0, index) for index in range(1, tail + 1))
    check_rows(rows, [1, 2, 3], [2, 3, -4])
    steps = [(index,) + (0,) * (tail - 1) for index in (1, 2, 3)]
    steps += [(-4,) + tuple(-index for index in range(2, tail + 1))]
    steps += [unit(tail, index) for index in range(1, tail)]
    check_graph(list(zip(*rows)), steps, [1, 2, 3] + [2] * tail, 4, 4)


if __name__ == "__main__":
    torsion_count = free_count = 0
    for rank in range(2, 9):
        for tail in range(2, 18):
            torsion_family(rank, rank - 1 + tail)
            torsion_count += 1
    for rank in range(1, 9):
        for tail in range(1, 17):
            for color_count in range(2, rank + 2):
                free_family(rank, rank + tail, color_count)
                free_count += 1
    for parameter in range(1, 33):
        rank_three_family(parameter)
    print(f"{torsion_count} matrices of (1) and {free_count} matrices of (3): all quotient, "
          "distinct-step, coloring, clique and row certificates hold.")
    print("32 matrices of (4), t=1,...,32: all quotient, distinct-step, coloring, clique "
          "and row certificates hold.")
