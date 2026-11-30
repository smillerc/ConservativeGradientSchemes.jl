using CoverageTools

root = dirname(@__DIR__)
covered, total = get_summary(process_folder(joinpath(root, "src")))
covered > 0 || error("Run the package tests with coverage enabled before generating the badge.")
percentage = string(round(100 * covered / total; digits = 1), "%")

write(
    joinpath(root, "coverage.svg"), """
    <svg xmlns="http://www.w3.org/2000/svg" width="116" height="20" role="img" aria-label="Coverage: $percentage">
      <title>Coverage: $percentage</title>
      <rect width="116" height="20" rx="3" fill="#555"/>
      <path fill="#2563a8" d="M66 0h47a3 3 0 0 1 3 3v14a3 3 0 0 1-3 3H66z"/>
      <g fill="#fff" font-family="Verdana, sans-serif" font-size="11" text-anchor="middle">
        <text x="33" y="14">coverage</text>
        <text x="91" y="14">$percentage</text>
      </g>
    </svg>
    """
)
