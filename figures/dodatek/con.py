import struct
import sys

def convert_text_to_binary(input_filename="input_samples.dat", output_filename="audio_data.bin"):
    """
    Reads floating-point numbers from a text file (one per line) and writes them 
    as a raw stream of 32-bit little-endian floating-point binary data.
    """
    print(f"Starting conversion of {input_filename}...")
    
    # Counter for tracking samples
    sample_count = 0

    try:
        with open(input_filename, 'r') as infile:
            with open(output_filename, 'wb') as outfile:
                for line in infile:
                    # Strip whitespace and check if the line is not empty
                    line = line.strip()
                    if not line:
                        continue
                    
                    try:
                        # 1. Parse the text line as a float
                        sample_value = float(line)
                        
                        # 2. Pack the float into binary (32-bit, Little Endian)
                        # 'f' is for 32-bit float, '<' is for Little Endian
                        binary_data = struct.pack('<f', sample_value)
                        
                        # 3. Write the binary data to the output file
                        outfile.write(binary_data)
                        sample_count += 1
                        
                    except ValueError:
                        # Handle lines that aren't valid numbers
                        print(f"Warning: Skipping non-numeric line: '{line}'")
                        
    except FileNotFoundError:
        print(f"Error: Input file '{input_filename}' not found.")
        sys.exit(1)
        
    print(f"Conversion complete. Wrote {sample_count} samples to '{output_filename}'.")
    print("Now you can run the FFmpeg command.")

# Run the conversion using default filenames
if __name__ == "__main__":
    convert_text_to_binary()
