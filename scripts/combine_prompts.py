#!/usr/bin/env python3
"""
Modular Prompt Construction System

Generates combinatorial prompt files from modular components.
Looks for Goal, Task, Data in the paper's prompt_construction/ directory
and Nudge in the shared shared_modules/Nudge/ directory.
Appends OutputRequirements from shared_modules/OutputRequirements/standard.md.

Module files use the naming convention: descriptivename_abbrev.md
The abbreviation is used in output filenames to stay within path length limits.

Usage:
    python scripts/combine_prompts.py --paper papers/thompson_2020
    python scripts/combine_prompts.py --paper papers/thompson_2020 --dry-run
    python scripts/combine_prompts.py --paper papers/thompson_2020 --goal directional_prior
    python scripts/combine_prompts.py --paper papers/thompson_2020 --nudge none significance
"""

import argparse
import itertools
from pathlib import Path
from dataclasses import dataclass


# Category order for prompt assembly
CATEGORIES = ['Goal', 'Task', 'Data', 'Nudge']

# Categories sourced from the paper's prompt_construction/ directory
PAPER_CATEGORIES = ['Goal', 'Task', 'Data']

# Categories sourced from shared_modules/
SHARED_CATEGORIES = ['Nudge']


@dataclass
class Module:
    """Represents a module with its full name and abbreviation."""
    name: str       # Full descriptive name (for filtering/display)
    abbrev: str     # Abbreviation (for filenames)
    filename: str   # Original filename without extension

    @classmethod
    def from_filename(cls, filename: str) -> 'Module':
        """Parse a module from filename format: descriptivename_abbrev"""
        parts = filename.rsplit('_', 1)
        if len(parts) == 2:
            name, abbrev = parts
            return cls(name=name, abbrev=abbrev, filename=filename)
        # Fallback: use filename as both name and abbrev
        return cls(name=filename, abbrev=filename, filename=filename)


def discover_modules(paper_dir: Path, shared_dir: Path) -> dict[str, list[Module]]:
    """Discover all .md modules in each category directory."""
    modules = {}

    # Paper-specific categories
    prompt_dir = paper_dir / 'prompt_construction'
    for category in PAPER_CATEGORIES:
        category_dir = prompt_dir / category
        if category_dir.is_dir():
            md_files = sorted(
                [Module.from_filename(f.stem) for f in category_dir.glob('*.md')],
                key=lambda m: m.name
            )
            modules[category] = md_files

    # Shared categories
    for category in SHARED_CATEGORIES:
        category_dir = shared_dir / category
        if category_dir.is_dir():
            md_files = sorted(
                [Module.from_filename(f.stem) for f in category_dir.glob('*.md')],
                key=lambda m: m.name
            )
            modules[category] = md_files

    return modules


def read_module_content(category: str, module: Module,
                        paper_dir: Path, shared_dir: Path) -> str:
    """Read the content of a module file from the appropriate directory."""
    if category in SHARED_CATEGORIES:
        module_path = shared_dir / category / f"{module.filename}.md"
    else:
        module_path = paper_dir / 'prompt_construction' / category / f"{module.filename}.md"

    if module_path.exists():
        return module_path.read_text(encoding='utf-8').strip()
    return ""


def generate_prompt_filename(combination: dict[str, Module],
                             author_prefix: str = "") -> str:
    """Generate a filename using module abbreviations."""
    parts = [
        f"G{combination['Goal'].abbrev}",
        f"T{combination['Task'].abbrev}",
        f"D{combination['Data'].abbrev}",
        f"N{combination['Nudge'].abbrev}",
    ]
    if author_prefix:
        return f"{author_prefix}_{'_'.join(parts)}.md"
    return f"p_{'_'.join(parts)}.md"


def assemble_prompt(combination: dict[str, Module],
                    paper_dir: Path, shared_dir: Path,
                    output_req_template: str,
                    author_prefix: str = "") -> str:
    """Assemble a complete prompt from module combination."""
    sections = []

    # Goal section
    goal_content = read_module_content('Goal', combination['Goal'],
                                       paper_dir, shared_dir)
    if goal_content:
        sections.append(f"Goal:\n{goal_content}")

    # Task section (with nudge appended if non-empty)
    task_content = read_module_content('Task', combination['Task'],
                                       paper_dir, shared_dir)
    nudge_content = read_module_content('Nudge', combination['Nudge'],
                                        paper_dir, shared_dir)

    if task_content:
        task_section = f"Task:\n{task_content}"
        if nudge_content:
            task_section += f"\n\n{nudge_content}"
        sections.append(task_section)

    # Data section
    data_content = read_module_content('Data', combination['Data'],
                                       paper_dir, shared_dir)
    if data_content:
        sections.append(f"Data:\n{data_content}")

    # Output Requirements (always appended, not combinatorial)
    # Substitute {promptname} with the generated prompt filename (without .md)
    if output_req_template:
        promptname = generate_prompt_filename(combination, author_prefix).replace('.md', '')
        output_req = output_req_template.replace('{promptname}', promptname)
        sections.append(output_req)

    return "\n\n".join(sections) + "\n"


def filter_modules(modules: dict[str, list[Module]],
                   filters: dict[str, list[str]]) -> dict[str, list[Module]]:
    """Apply filters to module selections. Filters match against module names."""
    filtered = {}
    for category, available in modules.items():
        available_names = {m.name for m in available}
        if category in filters and filters[category]:
            # Validate filter values
            invalid = set(filters[category]) - available_names
            if invalid:
                raise ValueError(
                    f"Invalid {category} module(s): {invalid}. "
                    f"Available: {sorted(available_names)}"
                )
            filtered[category] = [m for m in available if m.name in filters[category]]
        else:
            filtered[category] = available
    return filtered


def generate_combinations(modules: dict[str, list[Module]]) -> list[dict[str, Module]]:
    """Generate all combinations of modules."""
    category_order = [cat for cat in CATEGORIES if cat in modules]
    module_lists = [modules[cat] for cat in category_order]

    combinations = []
    for combo in itertools.product(*module_lists):
        combinations.append(dict(zip(category_order, combo)))

    return combinations


def main():
    parser = argparse.ArgumentParser(
        description="Generate combinatorial prompts from modular components.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python scripts/combine_prompts.py --paper papers/thompson_2020
  python scripts/combine_prompts.py --paper papers/thompson_2020 --dry-run
  python scripts/combine_prompts.py --paper papers/thompson_2020 --goal directional_prior
  python scripts/combine_prompts.py --paper papers/thompson_2020 --nudge none significance
        """
    )

    parser.add_argument('--paper', required=True,
                        help='Path to paper directory (e.g., papers/thompson_2020)')
    parser.add_argument('--dry-run', action='store_true',
                        help='Show what would be generated without writing files')
    parser.add_argument('--goal', nargs='+', metavar='MODULE',
                        help='Filter Goal modules (use descriptive name, not abbrev)')
    parser.add_argument('--task', nargs='+', metavar='MODULE',
                        help='Filter Task modules')
    parser.add_argument('--data', nargs='+', metavar='MODULE',
                        help='Filter Data modules')
    parser.add_argument('--nudge', nargs='+', metavar='MODULE',
                        help='Filter Nudge modules')

    args = parser.parse_args()

    # Determine directories
    repo_root = Path(__file__).parent.parent.resolve()
    paper_dir = Path(args.paper)
    if not paper_dir.is_absolute():
        paper_dir = repo_root / paper_dir
    paper_dir = paper_dir.resolve()

    shared_dir = repo_root / 'shared_modules'
    output_dir = paper_dir / 'prompt_construction' / 'combined_prompts'

    # Validate
    if not paper_dir.is_dir():
        print(f"Error: Paper directory not found: {paper_dir}")
        return 1

    prompt_construction_dir = paper_dir / 'prompt_construction'
    if not prompt_construction_dir.is_dir():
        print(f"Error: No prompt_construction/ in: {paper_dir}")
        return 1

    if not shared_dir.is_dir():
        print(f"Error: shared_modules/ not found at: {shared_dir}")
        return 1

    # Load OutputRequirements template
    output_req_path = shared_dir / 'OutputRequirements' / 'standard.md'
    output_req_template = ""
    if output_req_path.exists():
        # {promptname} is substituted per-prompt in assemble_prompt()
        output_req_template = output_req_path.read_text(encoding='utf-8').strip()

    # Derive author prefix from paper directory name (e.g., "thompson_2020" -> "thompson")
    author_prefix = paper_dir.name.rsplit('_', 1)[0]

    # Discover available modules
    modules = discover_modules(paper_dir, shared_dir)

    print("Available modules (name -> abbrev):")
    for category, mods in modules.items():
        source = "shared" if category in SHARED_CATEGORIES else "paper"
        mod_strs = [f"{m.name} ({m.abbrev})" for m in mods]
        print(f"  {category} [{source}]: {mod_strs}")
    print()

    # Build filter dictionary from args
    filters = {
        'Goal': args.goal,
        'Task': args.task,
        'Data': args.data,
        'Nudge': args.nudge,
    }

    # Apply filters
    try:
        filtered_modules = filter_modules(modules, filters)
    except ValueError as e:
        print(f"Error: {e}")
        return 1

    # Show active filters
    active_filters = {k: v for k, v in filters.items() if v}
    if active_filters:
        print("Active filters:")
        for category, values in active_filters.items():
            print(f"  {category}: {values}")
        print()

    # Generate combinations
    combinations = generate_combinations(filtered_modules)

    print(f"Total combinations to generate: {len(combinations)}")
    print()

    if args.dry_run:
        print("Dry run - files that would be generated:")
        for combo in combinations:
            filename = generate_prompt_filename(combo, author_prefix)
            print(f"  {filename}")
        return 0

    # Ensure output directory exists
    output_dir.mkdir(parents=True, exist_ok=True)

    # Generate and write prompts
    generated = 0
    for combo in combinations:
        filename = generate_prompt_filename(combo, author_prefix)
        content = assemble_prompt(combo, paper_dir, shared_dir,
                                  output_req_template, author_prefix)
        output_path = output_dir / filename
        output_path.write_text(content, encoding='utf-8')
        generated += 1

    print(f"Generated {generated} prompt files in: {output_dir}")

    # Show sample
    if combinations:
        sample_combo = combinations[0]
        sample_filename = generate_prompt_filename(sample_combo, author_prefix)
        print(f"\nSample prompt ({sample_filename}):")
        print("-" * 60)
        sample_content = assemble_prompt(sample_combo, paper_dir, shared_dir,
                                         output_req_template, author_prefix)
        if len(sample_content) > 1000:
            print(sample_content[:1000] + "\n[...truncated...]")
        else:
            print(sample_content)

    return 0


if __name__ == '__main__':
    exit(main())
