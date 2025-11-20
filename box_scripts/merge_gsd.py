import gsd.hoomd
import sys

def merge_gsd_files(output_file, *input_files):
    with gsd.hoomd.open(name=output_file, mode='w') as gsd_write:
        for input_file in input_files:
            with gsd.hoomd.open(name=input_file, mode='r') as gsd_read:
                for frame in gsd_read:
                    gsd_write.append(frame)

if __name__ == "__main__":
    if len(sys.argv) != 5:
        print("Usage: python merge_gsd_files.py output_file.gsd input_file1.gsd input_file2.gsd input_file3.gsd")
    else:
        output_file = sys.argv[1]
        input_files = sys.argv[2:]
        merge_gsd_files(output_file, *input_files)
        print(f"Merged {input_files} into {output_file}")
