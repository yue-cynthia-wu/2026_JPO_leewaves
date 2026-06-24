function isSymmetric = checkSymmetry(matrix)
    % Check if the matrix is symmetric about both the middle of its x-axis
    % and the middle of its y-axis
    % Input: matrix (2D array)
    % Output: isSymmetric (true if symmetric, false otherwise)

    [rows, cols] = size(matrix);

    % Check horizontal symmetry (about x-axis)
    if mod(cols, 2) == 0
        % For even number of columns, split the matrix into two halves
        leftHalf = matrix(:, 1:cols/2);
        rightHalf = matrix(:, cols:-1:cols/2+1);  % Flipped right half
    else
        % For odd number of columns, exclude the middle column
        leftHalf = matrix(:, 1:floor(cols/2));
        rightHalf = matrix(:, cols:-1:ceil(cols/2)+1);  % Flipped right half
    end

    isSymmetricX = isequal(leftHalf, rightHalf);  % Check horizontal symmetry

    % Check vertical symmetry (about y-axis)
    if mod(rows, 2) == 0
        % For even number of rows, split the matrix into two halves
        topHalf = matrix(1:rows/2, :);
        bottomHalf = matrix(rows:-1:rows/2+1, :);  % Flipped bottom half
    else
        % For odd number of rows, exclude the middle row
        topHalf = matrix(1:floor(rows/2), :);
        bottomHalf = matrix(rows:-1:ceil(rows/2)+1, :);  % Flipped bottom half
    end

    isSymmetricY = isequal(topHalf, bottomHalf);  % Check vertical symmetry

    % The matrix is symmetric about both axes if both checks are true
    if isSymmetricX && isSymmetricY
        isSymmetric = true;
        disp('The matrix is symmetric about both the x-axis and the y-axis.');
    else
        isSymmetric = false;
        disp('The matrix is NOT symmetric about both the x-axis and the y-axis.');
    end
end