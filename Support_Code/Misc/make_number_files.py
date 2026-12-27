from pathlib import Path

# ----- Settings: edit these -----
# Where the new folder gets created. "." means the directory you run the script from.
# Examples: r"/home/you/data"  or  r"C:\Users\you\Documents"
PARENT_DIRECTORY = r"."
FOLDER_NAME = "jun23_to_jun26_1055_24hr_samples"
FILE_NAME = "jun23_to_jun26_all_runs_24hrs"
# --------------------------------


def get_integer(prompt):
    """Keep asking until the user types a whole number."""
    while True:
        try:
            return int(input(prompt))
        except ValueError:
            print("Please enter a whole number.")


def main():
    first = get_integer("First number in the sequence: ")
    last = get_integer("Last number in the sequence: ")
    per_file = get_integer("How many numbers per text file: ")

    if last <= first:
        raise SystemExit("Error: the last number must be larger than the first.")
    if not 1 <= per_file <= last - first:
        raise SystemExit(f"Error: numbers per file must be from 1 to {last - first}.")

    folder = Path(PARENT_DIRECTORY) / FOLDER_NAME
    # Stop rather than mix new files with ones left over from an earlier run
    if folder.exists():
        raise SystemExit(f"Error: '{folder}' already exists. Delete it or change FOLDER_NAME.")
    folder.mkdir(parents=True)

    # The first number that goes in each file
    starts = range(first, last + 1, per_file)

    for file_number, start in enumerate(starts, start=1):
        end = min(start + per_file - 1, last)  # the final file may be shorter
        file_path = folder / f"{FILE_NAME}_{file_number}.txt"
        with open(file_path, "w") as f:
            for number in range(start, end + 1):
                f.write(f"{number}\n")

    print(f"Created {len(starts)} text files in '{folder.resolve()}'")


if __name__ == "__main__":
    main()
