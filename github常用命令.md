#github常用命令

新建仓库；  对齐github仓库；  克隆仓库； 

创建一个新的仓库：
git init

#与github仓库建立联系，origin是自己起的别名
git remote add origin https://github.com/TGD-001/singlecell

#查看github仓库信息
git remote -v

#克隆一个仓库
git clone <url>



#日常工作的命令
git add <file>
git add .

git commit -m 'message'
git commit a.txt -m "only commit a"
# 此时暂存区只剩 b.txt，没有清空

# 首次推送当前分支（简写）
git push -u origin main

git pull
git push




# 查看当前所有文件变更状态
git status

# 重命名/移动文件（自动记录git追踪，推荐）
git mv old.ipynb notebooks/new.ipynb

# 删除文件并加入暂存
git rm useless_test.py

# 1. 取消暂存（add之后，commit之前）
git reset HEAD 文件名
# 全部取消暂存
git reset HEAD .

# 3. 回退到某个历史版本（本地）
git reset --hard 提交哈希号

# 查看完整提交记录
git log
# 简洁单行日志
git log --oneline
# 看单个文件的修改历史
git log notebooks/demo.ipynb
# 查看单个文件完整提交日志
git log --oneline 你的文件路径


# 查看未add的代码改动（工作区 vs 暂存区）
git diff
# 查看已git add、待提交的代码（暂存区 vs 最新commit）
git diff --staged

# 只看单个文件差异
git diff notebooks/demo.ipynb


# 2. 还原文件到旧版本
git checkout b7892c1 -- singlecell/process.R


