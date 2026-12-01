# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

import os
import sys


def main():
    # CASA passes script args after `-c`, so require input and output MS paths.
    # Optional datacolumn=<corrected|data|...> selects the column to split (default corrected).
    datacolumn = 'corrected'
    positional = []
    for arg in sys.argv[1:]:
        if arg.startswith('datacolumn='):
            datacolumn = arg.split('=', 1)[1].lower()
        else:
            positional.append(arg)

    if len(positional) < 2:
        sys.exit('Usage: casa -c tools/casa_split_corrected_ms.py <input.ms> <output.ms> [field] [datacolumn=corrected]')

    input_ms = positional[0]
    output_ms = positional[1]
    field = positional[2] if len(positional) > 2 else ''

    if not os.path.isdir(input_ms):
        sys.exit(f'Input MS does not exist: {input_ms}')

    if os.path.isdir(output_ms):
        sys.exit(f'Output MS already exists: {output_ms}')

    # Split the selected column (CORRECTED_DATA by default) into a standalone MS.
    kwargs = {
        'vis': input_ms,
        'outputvis': output_ms,
        'usewtspectrum': True,
        'realmodelcol': True,
        'datacolumn': datacolumn,
    }

    if field.strip() != '':
        kwargs['field'] = field

    print(f'Splitting {datacolumn} column from {input_ms} -> {output_ms}')
    if field.strip() != '':
        print(f'Field selection: {field}')

    mstransform(**kwargs)

    # Save a checkpoint flag version on the newly created MS.
    flagmanager(vis=output_ms,
                mode='save',
                versionname='post-split-'+datacolumn)

    print(f'Done: {output_ms}')


if __name__ == '__main__':
    main()
