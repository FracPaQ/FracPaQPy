import xml.etree.ElementTree as ET
import re
import os
import argparse

def convert_svg_to_txt(filename):
    print('Converting .svg file to .txt file... (Python version)')

    # Parse the SVG file
    try:
        tree = ET.parse(filename)
        root = tree.getroot()
    except ET.ParseError as e:
        print(f'Failed to parse SVG file {filename}. Error: {e}')
        return 0
    except FileNotFoundError:
        print(f'File {filename} not found.')
        return 0

    # Namespace handling
    namespaces = {'svg': 'http://www.w3.org/2000/svg'}

    # Map to store data grouped by color
    color_map = {}

    # Find all elements
    for elem in root.iter():
        # Remove namespace prefix if present
        tag = re.sub(r'\{.*\}', '', elem.tag)

        # Extract stroke color
        stroke_color = extract_stroke_color(elem)
        if not stroke_color:
            stroke_color = '#000000'  # Default color

        # Process based on element type
        if tag == 'path':
            coords = parse_path_element(elem)
        elif tag == 'polyline':
            coords = parse_polyline_element(elem)
        elif tag == 'line':
            coords = parse_line_element(elem)
        else:
            continue  # Skip other elements

        # Skip if no coordinates were extracted
        if not coords:
            continue

        # Group data by color
        if stroke_color in color_map:
            color_map[stroke_color].append(coords)
        else:
            color_map[stroke_color] = [coords]

    # Write Output Files
    num_colors = len(color_map)
    if num_colors == 0:
        print('No elements found to write.')
        return 0

    all_coords = []

    for stroke_color, coord_list in color_map.items():
        # Generate output filename
        if num_colors == 1:
            out_filename = f"{os.path.splitext(filename)[0]}_converted.txt"
        else:
            color_str = re.sub(r'[^0-9A-Fa-f]', '', stroke_color)
            out_filename = f"{os.path.splitext(filename)[0]}_colour{color_str}_converted.txt"

        # Write coordinates to file
        try:
            with open(out_filename, 'w') as f:
                for coords in coord_list:
                    coord_strings = [f"{num:12.8f}" for num in coords]
                    f.write('\t'.join(coord_strings))
                    f.write('\n')
            print(f'Written file: {out_filename}')
        except IOError as e:
            print(f'Failed to write to file {out_filename}. Error: {e}')
            continue

        # Collect all coordinates for the combined file
        if num_colors > 1:
            all_coords.extend(coord_list)

    # Create an additional file with all strokes combined under default color
    if num_colors > 1:
        combined_filename = f"{os.path.splitext(filename)[0]}_colour000000_converted.txt"
        try:
            with open(combined_filename, 'w') as f:
                for coords in all_coords:
                    coord_strings = [f"{num:12.8f}" for num in coords]
                    f.write('\t'.join(coord_strings))
                    f.write('\n')
            print(f'Written combined file: {combined_filename}')
        except IOError as e:
            print(f'Failed to write to file {combined_filename}. Error: {e}')

    return num_colors

def extract_stroke_color(elem):
    # Try to get 'stroke' attribute directly
    stroke_color = elem.get('stroke')
    if stroke_color:
        return stroke_color.strip().upper()

    # Check if stroke is defined in 'style' attribute
    style = elem.get('style')
    if style:
        stroke_match = re.search(r'stroke:\s*(#[0-9A-Fa-f]{6})', style)
        if stroke_match:
            return stroke_match.group(1).strip().upper()
    return ''

def parse_path_element(elem):
    # Parses a <path> element and extracts coordinate data, handling relative and absolute commands
    coords = []
    d = elem.get('d')
    if not d:
        return coords

    # Simplify the path data by replacing commas with spaces
    d = d.replace(',', ' ')

    # Regular expression to split commands and parameters
    tokens = re.findall(r'([MmLlHhVvZz])([^MmLlHhVvZz]*)', d)

    curr_pos = [0.0, 0.0]  # Current position for relative commands
    coords_list = []       # List to store coordinate sequences

    for cmd, param_str in tokens:
        params = [float(s) for s in re.findall(r'[-+]?[0-9]*\.?[0-9]+', param_str)]
        i = 0

        if cmd == 'M':
            while i < len(params):
                x = params[i]
                y = params[i+1]
                coords_list.append([x, y])
                curr_pos = [x, y]
                i += 2
        elif cmd == 'm':
            while i < len(params):
                x = curr_pos[0] + params[i]
                y = curr_pos[1] + params[i+1]
                coords_list.append([x, y])
                curr_pos = [x, y]
                i += 2
        elif cmd == 'L':
            while i < len(params):
                x = params[i]
                y = params[i+1]
                coords_list.append([x, y])
                curr_pos = [x, y]
                i += 2
        elif cmd == 'l':
            while i < len(params):
                x = curr_pos[0] + params[i]
                y = curr_pos[1] + params[i+1]
                coords_list.append([x, y])
                curr_pos = [x, y]
                i += 2
        elif cmd in ('H', 'h'):
            while i < len(params):
                x = params[i]
                if cmd == 'h':
                    x += curr_pos[0]
                y = curr_pos[1]
                coords_list.append([x, y])
                curr_pos = [x, y]
                i += 1
        elif cmd in ('V', 'v'):
            while i < len(params):
                y = params[i]
                if cmd == 'v':
                    y += curr_pos[1]
                x = curr_pos[0]
                coords_list.append([x, y])
                curr_pos = [x, y]
                i += 1
        elif cmd in ('Z', 'z'):
            # Close path command; we can choose to handle it if needed
            pass
        else:
            print(f'Warning: Command {cmd} is not handled.')
            continue

    # Flatten coords_list to a single list, preserving x, y order
    for point in coords_list:
        coords.extend(point)
    return coords

def parse_polyline_element(elem):
    # Parses a <polyline> element and extracts coordinate data
    coords = []
    points = elem.get('points')
    if not points:
        return coords

    # Clean up the points string
    points_str = re.sub(r'[, ]+', ' ', points.strip())
    nums = [float(s) for s in points_str.strip().split()]
    coords = nums  # nums should already be in the format [x1, y1, x2, y2, ...]
    return coords

def parse_line_element(elem):
    # Parses a <line> element and extracts coordinate data
    coords = []
    try:
        x1 = float(elem.get('x1', '0'))
        y1 = float(elem.get('y1', '0'))
        x2 = float(elem.get('x2', '0'))
        y2 = float(elem.get('y2', '0'))
        coords = [x1, y1, x2, y2]
    except (TypeError, ValueError):
        pass
    return coords

def main():
    parser = argparse.ArgumentParser(description='Convert SVG file to text file of coordinates.')
    parser.add_argument('svg_file', help='Path to the SVG file to convert.')

    args = parser.parse_args()

    # Call the function with the input SVG file
    rc = convert_svg_to_txt(args.svg_file)

    print(f'Number of colors processed: {rc}')

if __name__ == '__main__':
    main()
