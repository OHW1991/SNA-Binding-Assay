function cleanupFoVDebugFolders(imageRoot)
%CLEANUPFOVDEBUGFOLDERS  Recursively delete old "FoV Debug" folders.
%
%   cleanupFoVDebugFolders()
%       Looks under pwd/ImageData and removes all folders named "FoV Debug".
%
%   cleanupFoVDebugFolders(imageRoot)
%       Looks under the specified imageRoot instead.
%
%   Only folders whose name is exactly "FoV Debug" are removed.

    if nargin < 1 || isempty(imageRoot)
        imageRoot = fullfile(pwd, 'ImageData');
    end

    if ~isfolder(imageRoot)
        error('cleanupFoVDebugFolders:NotFound', ...
              'Image root folder not found: %s', imageRoot);
    end

    fprintf('Scanning for "FoV Debug" folders under: %s\n', imageRoot);

    deletedCount = deleteFoVDebugRecursively(imageRoot);

    fprintf('Done. Deleted %d "FoV Debug" folder(s).\n', deletedCount);
end

function count = deleteFoVDebugRecursively(currentDir)
    count = 0;
    d = dir(currentDir);

    for k = 1:numel(d)
        if ~d(k).isdir
            continue;
        end

        name = d(k).name;
        if strcmp(name, '.') || strcmp(name, '..')
            continue;
        end

        fullPath = fullfile(currentDir, name);

        if strcmp(name, 'FoV Debug')
            % Delete this folder and everything inside it
            fprintf('Deleting folder: %s\n', fullPath);
            try
                rmdir(fullPath, 's');
                count = count + 1;
            catch ME
                warning('Failed to delete %s: %s', fullPath, ME.message);
            end
        else
            % Recurse into subdirectory
            count = count + deleteFoVDebugRecursively(fullPath);
        end
    end
end
